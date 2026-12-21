#!/usr/bin/env python3
"""Fetch, deterministically freeze 2D XY, and verify |E| >= 1,000 public hypergraph benchmarks.

Experiment ID: visnotes_scale_1k_bench_01
Outputs under experiments/visnotes_scale_1k_bench_01/data/:
  - raw/ : verbatim downloaded source archives/files
  - *.json : unified frozen-XY hypergraph JSON files compatible with
             solve_layers_compact.py, experiments/visnotes_visibility.py,
             and experiments/clique_core_shell.py
  - datasets_manifest.json : provenance, SHA-256 digests, metrics, and
                             verification audit for all datasets and
                             unavailable/excluded candidates.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from datetime import datetime, timezone
import gzip
from hashlib import sha256
import io
import json
import math
from pathlib import Path
import sys
import time
import urllib.request
from typing import Any

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh
from shapely.geometry import Polygon

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from experiments.clique_core_shell import CliqueCoreShellConfig, extract_clique_core
from experiments.tree_optimization_comparison_01.review_results import file_hash, make_geometry
from experiments.visnotes_metrics import overlap_bounds
from experiments.visnotes_revision_01.data.io_utils import REG, write_json
from experiments.visnotes_revision_01.data.prepare_hgpolyvis_benchmarks import parse_er_file
from experiments.visnotes_visibility import evaluate_visibility, extract_overlaps_independent
from solve_layers_compact import extract_overlaps_strtree, initial_coloring
from solve_layers_tree import prepare_problem
from solve_polygon_layout import PolygonProblem, measure, starrize

EXPERIMENT_ID = "visnotes_scale_1k_bench_01"
DEFAULT_DATA_DIR = Path(__file__).resolve().parent / "data"
USER_AGENT = "visnotes-scale-1k-bench-data-scout/1.0"

HGPOLYVIS_COMMIT_PRIMAL = "36475f4a2a0a7e4a52bc0b5c749d2730b8df096e"
HGPOLYVIS_COMMIT_DUAL = "9ac6f50ef8"
VISPUBDATA_COMMIT = "main"
SCHOLP_COMMIT = "master"

HGPOLYVIS_SPECS = (
    {
        "dataset_id": "dblp_tvcg_2013_2020",
        "output_filename": "dblp_tvcg_2013_2020.json",
        "raw_relpath": "raw/hgpolyvis/publishing_TVCG_2013_2020.er",
        "url": "https://raw.githubusercontent.com/peterdanieloliver/HGPolyVis/36475f4a2a/Data/PaperAuthor_DBLP/publishing_TVCG_2013_2020.er",
        "title": "IEEE TVCG (2013-2020) [Primal]",
        "domain": "coauthorship_hgpolyvis_dblp",
        "source_paper": "Oliver et al. (TVCG 2025, Structure-Aware Simplification for Hypergraph Visualization)",
        "license": "CC0 1.0 Public Domain Dedication (DBLP via HGPolyVis)",
        "extraction_rule": (
            "Verbatim download of Data/PaperAuthor_DBLP/publishing_TVCG_2013_2020.er "
            "from peterdanieloliver/HGPolyVis commit 36475f4a2a (removed in later HEAD commit 39fd90a085); "
            "published 2D XY coordinates preserved verbatim."
        ),
    },
    {
        "dataset_id": "dblp_tvcg_2013_2020_dual",
        "output_filename": "dblp_tvcg_2013_2020_dual.json",
        "raw_relpath": "raw/hgpolyvis/publishing_TVCG_2013_2020_dual.er",
        "url": "https://raw.githubusercontent.com/peterdanieloliver/HGPolyVis/9ac6f50ef8/Data/PaperAuthor_DBLP/publishing_TVCG_2013_2020_dual.er",
        "title": "IEEE TVCG (2013-2020) [Dual]",
        "domain": "coauthorship_hgpolyvis_dblp_dual",
        "source_paper": "Oliver et al. (TVCG 2025, HGPolyVis dual representation)",
        "license": "CC0 1.0 Public Domain Dedication (DBLP via HGPolyVis)",
        "extraction_rule": (
            "Verbatim download of Data/PaperAuthor_DBLP/publishing_TVCG_2013_2020_dual.er "
            "from peterdanieloliver/HGPolyVis commit 9ac6f50ef8 (authors=hyperedges, papers=vertices); "
            "published 2D XY coordinates preserved verbatim."
        ),
    },
    {
        "dataset_id": "dblp_tpami_2013_2020_dual",
        "output_filename": "dblp_tpami_2013_2020_dual.json",
        "raw_relpath": "raw/hgpolyvis/publishing_TPAMI_2013_2020_dual.er",
        "url": "https://raw.githubusercontent.com/peterdanieloliver/HGPolyVis/9ac6f50ef8/Data/PaperAuthor_DBLP/publishing_TPAMI_2013_2020_dual.er",
        "title": "IEEE TPAMI (2013-2020) [Dual]",
        "domain": "coauthorship_hgpolyvis_dblp_dual",
        "source_paper": "Oliver et al. (TVCG 2024/2025, HGPolyVis dual representation)",
        "license": "CC0 1.0 Public Domain Dedication (DBLP via HGPolyVis)",
        "extraction_rule": (
            "Verbatim download of Data/PaperAuthor_DBLP/publishing_TPAMI_2013_2020_dual.er "
            "from peterdanieloliver/HGPolyVis commit 9ac6f50ef8 (authors=hyperedges, papers=vertices); "
            "published 2D XY coordinates preserved verbatim."
        ),
    },
    {
        "dataset_id": "dblp_tvcg_2015_2017_dual",
        "output_filename": "dblp_tvcg_2015_2017_dual.json",
        "raw_relpath": "raw/hgpolyvis/publishing_TVCG_2015_2017_dual.er",
        "url": "https://raw.githubusercontent.com/peterdanieloliver/HGPolyVis/9ac6f50ef8/Data/PaperAuthor_DBLP/publishing_TVCG_2015_2017_dual.er",
        "title": "IEEE TVCG (2015-2017) [Dual]",
        "domain": "coauthorship_hgpolyvis_dblp_dual",
        "source_paper": "Oliver et al. (TVCG 2024/2025, HGPolyVis dual representation)",
        "license": "CC0 1.0 Public Domain Dedication (DBLP via HGPolyVis)",
        "extraction_rule": (
            "Verbatim download of Data/PaperAuthor_DBLP/publishing_TVCG_2015_2017_dual.er "
            "from peterdanieloliver/HGPolyVis commit 9ac6f50ef8 (authors=hyperedges, papers=vertices); "
            "published 2D XY coordinates preserved verbatim."
        ),
    },
)

VISPUBDATA_URL = (
    "https://raw.githubusercontent.com/pisenberg/vispubdata/main/"
    "vispubdata-update/results/vispubdata-update.csv"
)

SCHOLP_BASE = "https://raw.githubusercontent.com/arbenson/ScHoLP-Data/master"


def download_if_needed(url: str, dest: Path, skip_download: bool = False) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if skip_download and dest.is_file():
        return dest
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=60) as resp:
        data = resp.read()
    dest.write_bytes(data)
    return dest


def bundle_sha256(paths: list[Path]) -> str:
    h = sha256()
    for p in sorted(paths, key=lambda x: x.name):
        h.update(p.name.encode("utf-8"))
        h.update(b"\0")
        h.update(file_hash(p).encode("ascii"))
        h.update(b"\n")
    return h.hexdigest()


def largest_connected_component(edges_members: list[tuple[Any, ...]]) -> set[Any]:
    adj: dict[Any, set[Any]] = defaultdict(set)
    for members in edges_members:
        for u in members:
            adj[u].update(members)
    seen: set[Any] = set()
    best: list[Any] = []
    for u in sorted(adj):
        if u in seen:
            continue
        queue = [u]
        seen.add(u)
        comp = []
        while queue:
            cur = queue.pop()
            comp.append(cur)
            for nxt in sorted(adj[cur]):
                if nxt not in seen:
                    seen.add(nxt)
                    queue.append(nxt)
        if len(comp) > len(best) or (len(comp) == len(best) and comp and best and min(comp) < min(best)):
            best = comp
    return set(best)


def freeze_deterministic_xy_large(
    nodes_in: list[dict[str, Any]],
    edges_in: list[dict[str, Any]],
    *,
    iterations: int = 120,
    scale: float = 15.0,
    block_size: int = 512,
) -> dict[str, Any]:
    """Deterministic one-shot 2D XY freezing for coordinate-less connected hypergraphs.

    Uses clique-expansion weighted Laplacian spectral initialization (dense eigh for n <= 600,
    deterministic shift-invert sparse eigsh with fixed starting vector v0 and canonical sign
    alignment for n > 600), golden-angle symmetry breaking, exact vectorized Fruchterman-Reingold
    repulsion-attraction sweeps (zero random state), and starrize boundary ordering.
    """
    nodes = [dict(nd) for nd in nodes_in]
    edges = [dict(ed) for ed in edges_in]
    n = len(nodes)
    if n == 0:
        raise ValueError("Cannot freeze XY for an empty hypergraph.")
    id_to_idx = {nd["id"]: idx for idx, nd in enumerate(nodes)}

    adj = np.zeros((n, n), dtype=np.float64)
    for edge in edges:
        mems = [id_to_idx[nid] for nid in dict.fromkeys(edge["nodes"])]
        if len(mems) < 2:
            continue
        w = 1.0 / (len(mems) - 1)
        for a in range(len(mems)):
            u = mems[a]
            for b in range(a + 1, len(mems)):
                v = mems[b]
                adj[u, v] += w
                adj[v, u] += w

    if n == 1:
        pos = np.zeros((1, 2), dtype=np.float64)
    elif n == 2:
        pos = np.array([[-1.0, 0.0], [1.0, 0.0]], dtype=np.float64)
    else:
        if n <= 600:
            deg = adj.sum(axis=1)
            lap = np.diag(deg) - adj
            _, eigvecs = np.linalg.eigh(lap)
            vecs = eigvecs[:, :3].copy()
        else:
            sp_adj = sparse.csr_matrix(adj)
            deg = np.asarray(sp_adj.sum(axis=1)).ravel()
            lap = sparse.diags(deg) - sp_adj
            v0 = np.cos(np.arange(n, dtype=np.float64) * 1.618033988749895)
            vals, vecs = eigsh(lap, k=3, sigma=-1e-3, which="LM", v0=v0, tol=1e-6, maxiter=2000)
            order = np.argsort(vals)
            vecs = vecs[:, order]
        for col in (1, 2):
            idx_max = int(np.argmax(np.abs(vecs[:, col])))
            if vecs[idx_max, col] < 0.0:
                vecs[:, col] = -vecs[:, col]
        pos = vecs[:, 1:3].copy()
        if pos.shape[1] < 2 or np.linalg.norm(pos) < 1e-10:
            angles = np.linspace(0.0, 2.0 * math.pi, n, endpoint=False)
            pos = np.column_stack((np.cos(angles), np.sin(angles)))

        golden = math.pi * (3.0 - math.sqrt(5.0))
        idx_arr = np.arange(n, dtype=np.float64)
        pos[:, 0] += 1e-3 * np.cos(idx_arr * golden)
        pos[:, 1] += 1e-3 * np.sin(idx_arr * golden)

        pos -= pos.mean(axis=0)
        rms = float(np.sqrt(np.mean(np.sum(pos * pos, axis=1))))
        if rms > 1e-12:
            pos *= scale / rms

        k_opt = scale / math.sqrt(max(n, 1))
        k2 = k_opt * k_opt
        src_idx, dst_idx = np.nonzero(np.triu(adj, k=1))
        src_w = adj[src_idx, dst_idx]

        for step in range(iterations):
            temp = (0.15 * scale) * (1.0 - step / max(iterations, 1))
            disp = np.zeros_like(pos)
            for s0 in range(0, n, block_size):
                s1 = min(s0 + block_size, n)
                diff = pos[s0:s1, None, :] - pos[None, :, :]
                dist2 = np.sum(diff * diff, axis=2)
                rows = np.arange(s1 - s0)
                dist2[rows, s0 + rows] = np.inf
                dist2_safe = np.maximum(dist2, 1e-12)
                inv = k2 / (dist2_safe * np.sqrt(dist2_safe))
                inv[rows, s0 + rows] = 0.0
                disp[s0:s1] += np.einsum("ij,ijk->ik", inv, diff)
            if len(src_idx):
                diff_e = pos[src_idx] - pos[dst_idx]
                dist_e = np.linalg.norm(diff_e, axis=1)
                force_e = ((dist_e * src_w) / max(k_opt, 1e-9))[:, None] * (
                    diff_e / np.maximum(dist_e, 1e-12)[:, None]
                )
                np.add.at(disp, src_idx, -force_e)
                np.add.at(disp, dst_idx, force_e)
            dnorm = np.linalg.norm(disp, axis=1)
            pos += disp / np.maximum(dnorm, 1e-12)[:, None] * np.minimum(dnorm, temp)[:, None]

    pos -= pos.mean(axis=0)
    for idx, node in enumerate(nodes):
        node["x"] = round(float(pos[idx, 0]), 12)
        node["y"] = round(float(pos[idx, 1]), 12)

    pos_arr = np.array([[nd["x"], nd["y"]] for nd in nodes], dtype=np.float64)
    frozen_edges = []
    for edge in edges:
        mems = [id_to_idx[nid] for nid in dict.fromkeys(edge["nodes"])]
        if len(mems) >= 3:
            ordered = [nodes[i]["id"] for i in starrize(mems, pos_arr).tolist()]
        else:
            ordered = [nodes[i]["id"] for i in mems]
        frozen_edges.append({k: v for k, v in edge.items() if k != "layer"} | {"nodes": ordered})
    return {"nodes": nodes, "hyperedges": frozen_edges}


def disambiguate_labels(raw_labels: list[str]) -> tuple[list[str], int]:
    seen_ci: dict[str, int] = {}
    out: list[str] = []
    disamb_count = 0
    for idx, raw in enumerate(raw_labels):
        lbl = raw.strip() or f"node_{idx}"
        key = lbl.lower()
        if key in seen_ci:
            lbl = f"{lbl} [id={idx}]"
            disamb_count += 1
        seen_ci[lbl.lower()] = idx
        out.append(lbl)
    return out, disamb_count


def build_vispubdata_2010_2021_lcc(raw_csv: Path) -> tuple[dict[str, Any], dict[str, Any]]:
    raw_text = raw_csv.read_text(encoding="utf-8-sig", errors="replace")
    rows = list(csv.DictReader(io.StringIO(raw_text)))
    filtered_papers: list[tuple[str, str, tuple[str, ...]]] = []
    for row_idx, row in enumerate(rows):
        try:
            year = int(row.get("Year", ""))
        except ValueError:
            continue
        if not (2010 <= year <= 2021):
            continue
        auth_raw = (row.get("AuthorNames-Deduped") or row.get("AuthorNames") or "").strip()
        if not auth_raw:
            continue
        authors = tuple(dict.fromkeys(a.strip() for a in auth_raw.split(";") if a.strip()))
        if not authors:
            continue
        doi = (row.get("DOI") or f"row_{row_idx}").strip()
        title = (row.get("Title") or f"paper_{row_idx}").strip()
        filtered_papers.append((doi, title, authors))

    lcc_authors = largest_connected_component([auths for _, _, auths in filtered_papers])
    sorted_authors = sorted(lcc_authors)
    labels, disamb_count = disambiguate_labels(sorted_authors)
    author_to_id = {name: i for i, name in enumerate(sorted_authors)}
    nodes = [{"id": i, "label": labels[i]} for i in range(len(sorted_authors))]
    edges = []
    eid = 0
    for doi, title, auths in filtered_papers:
        if auths[0] in lcc_authors:
            edges.append({
                "id": eid,
                "label": f"{title} [{doi}]",
                "nodes": [author_to_id[a] for a in auths],
            })
            eid += 1

    frozen = freeze_deterministic_xy_large(nodes, edges, iterations=120, scale=20.0)
    meta = {
        "window_years": [2010, 2021],
        "papers_in_window": len(filtered_papers),
        "lcc_papers": len(edges),
        "lcc_authors": len(nodes),
        "label_disambiguations": disamb_count,
    }
    return frozen, meta


def load_scholp_unique_simplices(raw_dir: Path, name: str) -> tuple[list[tuple[int, ...]], Counter, dict[int, str]]:
    nverts = [
        int(x)
        for x in gzip.decompress((raw_dir / f"{name}-nverts.txt.gz").read_bytes()).decode("utf-8").splitlines()
        if x.strip()
    ]
    simplices = [
        int(x)
        for x in gzip.decompress((raw_dir / f"{name}-simplices.txt.gz").read_bytes()).decode("utf-8").splitlines()
        if x.strip()
    ]
    node_labels: dict[int, str] = {}
    nl_path = raw_dir / f"{name}-node-labels.txt.gz"
    if nl_path.is_file():
        for line in gzip.decompress(nl_path.read_bytes()).decode("utf-8", errors="replace").splitlines():
            parts = line.strip().split(" ", 1)
            if len(parts) == 2:
                node_labels[int(parts[0])] = parts[1].strip()
    idx = 0
    counts: Counter = Counter()
    order: list[tuple[int, ...]] = []
    for nv in nverts:
        s = tuple(sorted(set(simplices[idx : idx + nv])))
        idx += nv
        if not s:
            continue
        if s not in counts:
            order.append(s)
        counts[s] += 1
    return order, counts, node_labels


def build_cornell_contact_hs_top1050(raw_dir: Path) -> tuple[dict[str, Any], dict[str, Any]]:
    order, counts, _ = load_scholp_unique_simplices(raw_dir, "contact-high-school")
    ge3_sorted = sorted(
        [e for e in order if len(e) >= 3],
        key=lambda e: (-counts[e], -len(e), e),
    )
    top_k = ge3_sorted[:1050]
    lcc_nodes = largest_connected_component(top_k)
    selected = [e for e in top_k if e[0] in lcc_nodes]
    sorted_nodes = sorted(lcc_nodes)
    u2id = {u: i for i, u in enumerate(sorted_nodes)}
    nodes = [{"id": i, "label": f"student_{u}"} for i, u in enumerate(sorted_nodes)]
    edges = [
        {
            "id": i,
            "label": f"hs_contact_group_{i} (freq={counts[e]})",
            "nodes": [u2id[u] for u in e],
        }
        for i, e in enumerate(selected)
    ]
    frozen = freeze_deterministic_xy_large(nodes, edges, iterations=120, scale=15.0)
    meta = {
        "total_unique_simplices": len(order),
        "total_unique_ge3": len(ge3_sorted),
        "top_k_requested": 1050,
        "selected_lcc_edges": len(selected),
        "selected_lcc_nodes": len(sorted_nodes),
        "min_selected_frequency": min(counts[e] for e in selected),
        "max_selected_frequency": max(counts[e] for e in selected),
    }
    return frozen, meta


def build_cornell_email_enron_full(raw_dir: Path) -> tuple[dict[str, Any], dict[str, Any]]:
    order, counts, node_labels = load_scholp_unique_simplices(raw_dir, "email-Enron")
    sorted_nodes = sorted({u for e in order for u in e})
    raw_lbls = [node_labels.get(u, f"enron_emp_{u}") for u in sorted_nodes]
    labels, disamb_count = disambiguate_labels(raw_lbls)
    u2id = {u: i for i, u in enumerate(sorted_nodes)}
    nodes = [{"id": i, "label": labels[i]} for i in range(len(sorted_nodes))]
    edges = [
        {
            "id": i,
            "label": f"enron_email_group_{i} (freq={counts[e]})",
            "nodes": [u2id[u] for u in e],
        }
        for i, e in enumerate(order)
    ]
    frozen = freeze_deterministic_xy_large(nodes, edges, iterations=120, scale=15.0)
    meta = {
        "total_unique_simplices": len(order),
        "label_disambiguations": disamb_count,
    }
    return frozen, meta


def verify_and_summarize(
    out_path: Path,
    data: dict[str, Any],
    *,
    dataset_id: str,
    title: str,
    domain: str,
    source_paper: str,
    source_urls: list[str],
    license_str: str,
    raw_files: list[Path],
    xy_freeze_policy: str,
    xy_freeze_params: dict[str, Any],
    extraction_rule: str,
    extra_meta: dict[str, Any],
) -> dict[str, Any]:
    # 1. Structural integrity checks: unique node IDs, valid member refs, no dup vertices per edge, valid simple polygons
    node_ids = [nd["id"] for nd in data["nodes"]]
    if len(node_ids) != len(set(node_ids)):
        raise ValueError(f"{dataset_id}: duplicate node IDs found.")
    node_id_set = set(node_ids)
    xy_map: dict[Any, tuple[float, float]] = {}
    for nd in data["nodes"]:
        x, y = float(nd["x"]), float(nd["y"])
        if not (math.isfinite(x) and math.isfinite(y)):
            raise ValueError(f"{dataset_id}: non-finite coordinates on node {nd['id']}.")
        xy_map[nd["id"]] = (x, y)

    bad_polygons = 0
    dup_edge_vertices = 0
    for edge in data["hyperedges"]:
        mems = edge["nodes"]
        if len(mems) != len(set(mems)):
            dup_edge_vertices += 1
        for nid in mems:
            if nid not in node_id_set:
                raise ValueError(f"{dataset_id}: hyperedge {edge['id']} references unknown node {nid}.")
        if len(mems) >= 3:
            poly = Polygon([xy_map[nid] for nid in mems])
            if (not poly.is_valid) or (not poly.is_simple) or poly.is_empty or poly.area <= 1e-9:
                bad_polygons += 1

    if dup_edge_vertices != 0:
        raise ValueError(f"{dataset_id}: {dup_edge_vertices} hyperedges contain duplicate vertices.")
    if bad_polygons != 0:
        raise ValueError(f"{dataset_id}: {bad_polygons} polygons are invalid, self-intersecting, or degenerate.")

    # 2. Compatibility checks across solve_layers_compact, clique_core_shell, visnotes_visibility
    overlaps_solver = extract_overlaps_strtree(data)
    overlaps_indep = extract_overlaps_independent(data)
    if tuple(overlaps_solver) != tuple(overlaps_indep):
        raise RuntimeError(f"{dataset_id}: solver STRtree overlaps != independent STRtree overlaps.")

    problem = prepare_problem(data, reg=REG, overlaps=overlaps_solver)
    dsatur_layers = initial_coloring(problem, "dsatur")
    adj_sets = [set() for _ in range(len(data["hyperedges"]))]
    for u, v in overlaps_solver:
        adj_sets[u].add(v)
        adj_sets[v].add(u)
    core_indices, core_method = extract_clique_core(adj_sets, mode="auto")
    vis = evaluate_visibility(data, dsatur_layers, overlaps=overlaps_indep)
    if vis["overlap_violation_count"] != 0:
        raise RuntimeError(f"{dataset_id}: DSATUR produced overlap_violation_count={vis['overlap_violation_count']}.")

    # 3. Shape metrics and overlap bounds
    geometry = make_geometry(out_path, REG)
    poly_prob = PolygonProblem(data)
    shape = measure(poly_prob, poly_prob.initial, reorder=False)
    if shape["invalid_faces"] != 0 or shape["degenerate_faces"] != 0:
        raise RuntimeError(
            f"{dataset_id}: shape check failed invalid_faces={shape['invalid_faces']}, "
            f"degenerate_faces={shape['degenerate_faces']}"
        )
    ob = overlap_bounds(geometry.size, geometry.overlaps)

    xs = [nd["x"] for nd in data["nodes"]]
    ys = [nd["y"] for nd in data["nodes"]]
    x_span = max(xs) - min(xs)
    y_span = max(ys) - min(ys)
    arities = Counter(len(e["nodes"]) for e in data["hyperedges"])

    raw_records = [
        {
            "path": p.relative_to(REPO_ROOT).as_posix() if p.is_relative_to(REPO_ROOT) else str(p),
            "size_bytes": p.stat().st_size,
            "sha256": file_hash(p),
        }
        for p in raw_files
    ]

    return {
        "dataset_id": dataset_id,
        "file": out_path.name,
        "path": out_path.relative_to(REPO_ROOT).as_posix() if out_path.is_relative_to(REPO_ROOT) else str(out_path),
        "title": title,
        "domain": domain,
        "source_paper": source_paper,
        "source_urls": source_urls,
        "license": license_str,
        "raw_files": raw_records,
        "raw_sha256": raw_records[0]["sha256"] if len(raw_records) == 1 else bundle_sha256(raw_files),
        "frozen_json_sha256": file_hash(out_path),
        "problem_signature": geometry.hashes["problem_signature"],
        "overlaps_sha256": geometry.hashes["overlaps_sha256"],
        "xy_freeze_policy": xy_freeze_policy,
        "xy_freeze_params": xy_freeze_params,
        "extraction_rule": extraction_rule,
        "vertex_count": len(data["nodes"]),
        "hyperedge_count": len(data["hyperedges"]),
        "faces": shape["faces"],
        "polygon_count": sum(v for k, v in arities.items() if k >= 3),
        "binary_count": arities.get(2, 0),
        "unary_count": arities.get(1, 0),
        "max_arity": max(arities),
        "overlap_count": ob["overlap_count"],
        "clique_lower_bound": ob["clique_lower_bound"],
        "clique_witness_indices": ob["clique_witness_indices"],
        "dsatur_upper_bound": ob["dsatur_upper_bound"],
        "chromatic_number": ob["chromatic_number"],
        "shape_metrics": shape,
        "x_bounds": [min(xs), max(xs)],
        "y_bounds": [min(ys), max(ys)],
        "x_span": x_span,
        "y_span": y_span,
        "aspect_ratio_xy": max(x_span, y_span) / max(min(x_span, y_span), 1e-12),
        "compatibility_verification": {
            "strtree_matches_independent": True,
            "all_polygons_simple_and_valid": True,
            "zero_duplicate_vertices_in_edges": True,
            "nodes_hyperedges_consistent": True,
            "prepare_problem_ok": True,
            "dsatur_ok": True,
            "clique_core_extract_ok": True,
            "clique_core_size": len(core_indices),
            "clique_core_method": core_method,
            "visibility_audit_ok": True,
            "dsatur_used_layers": int(dsatur_layers.max()) + 1,
            "dsatur_mvar": float(vis["mvar"]),
            "dsatur_sop50": int(vis["sop50"]),
            "dsatur_overlap_violations": int(vis["overlap_violation_count"]),
            "valid_face_count": int(vis["valid_face_count"]),
        },
        "extra_metadata": extra_meta,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=DEFAULT_DATA_DIR)
    parser.add_argument("--skip-download", action="store_true", help="Reuse existing raw files if present.")
    args = parser.parse_args(argv)

    data_dir: Path = args.data_dir
    data_dir.mkdir(parents=True, exist_ok=True)
    t_start = time.perf_counter()

    datasets_manifest: dict[str, Any] = {}

    # 1. HGPolyVis / DBLP |E| >= 1,000 datasets (published 2D XY preserved verbatim)
    for spec in HGPOLYVIS_SPECS:
        t0 = time.perf_counter()
        raw_path = download_if_needed(spec["url"], data_dir / spec["raw_relpath"], skip_download=args.skip_download)
        data, parse_meta = parse_er_file(raw_path)
        out_path = data_dir / spec["output_filename"]
        write_json(out_path, data)
        entry = verify_and_summarize(
            out_path,
            data,
            dataset_id=spec["dataset_id"],
            title=spec["title"],
            domain=spec["domain"],
            source_paper=spec["source_paper"],
            source_urls=[spec["url"]],
            license_str=spec["license"],
            raw_files=[raw_path],
            xy_freeze_policy="published_2d_coordinates_frozen_verbatim",
            xy_freeze_params={},
            extraction_rule=spec["extraction_rule"],
            extra_meta={"parse_metadata": parse_meta},
        )
        datasets_manifest[spec["dataset_id"]] = entry
        print(
            f"[OK] {spec['dataset_id']}: V={entry['vertex_count']}, E={entry['hyperedge_count']}, "
            f"faces={entry['faces']}, |C|={entry['overlap_count']}, omega={entry['clique_lower_bound']}, "
            f"K_dsatur={entry['dsatur_upper_bound']} ({time.perf_counter() - t0:.1f}s)",
            flush=True,
        )

    # 2. Vispubdata (IEEE VIS 2010-2021 LCC, deterministic 2D XY + starrize)
    t0 = time.perf_counter()
    vis_raw = download_if_needed(
        VISPUBDATA_URL,
        data_dir / "raw" / "vispubdata" / "vispubdata-update.csv",
        skip_download=args.skip_download,
    )
    vis_data, vis_meta = build_vispubdata_2010_2021_lcc(vis_raw)
    vis_out = data_dir / "vispubdata_2010_2021_lcc.json"
    write_json(vis_out, vis_data)
    vis_entry = verify_and_summarize(
        vis_out,
        vis_data,
        dataset_id="vispubdata_2010_2021_lcc",
        title="IEEE VIS Vispubdata (2010-2021, LCC)",
        domain="coauthorship_vispubdata",
        source_paper="Isenberg et al. (TVCG 2017, vispubdata.org; maintained at pisenberg/vispubdata)",
        source_urls=[
            VISPUBDATA_URL,
            "https://github.com/pisenberg/vispubdata",
            "https://sites.google.com/site/vispubdata/home",
        ],
        license_str="MIT License (pisenberg/vispubdata repository) / Public bibliographic metadata",
        raw_files=[vis_raw],
        xy_freeze_policy="deterministic_spectral_fr_starrize_oneshot",
        xy_freeze_params={"iterations": 120, "scale": 20.0, "eigsh_sigma": -1e-3, "rng_seed": None},
        extraction_rule=(
            "Filter vispubdata-update.csv to Year in [2010, 2021] using deduplicated author list "
            "(AuthorNames-Deduped, fallback AuthorNames), deduplicate authors within each paper, "
            "and extract the largest connected component (LCC)."
        ),
        extra_meta=vis_meta,
    )
    datasets_manifest["vispubdata_2010_2021_lcc"] = vis_entry
    print(
        f"[OK] vispubdata_2010_2021_lcc: V={vis_entry['vertex_count']}, E={vis_entry['hyperedge_count']}, "
        f"faces={vis_entry['faces']}, |C|={vis_entry['overlap_count']}, omega={vis_entry['clique_lower_bound']}, "
        f"K_dsatur={vis_entry['dsatur_upper_bound']} ({time.perf_counter() - t0:.1f}s)",
        flush=True,
    )

    # 3a. Cornell ScHoLP-Data: contact-high-school (top-1050 most frequent |V_e| >= 3 simplices, LCC)
    t0 = time.perf_counter()
    hs_dir = data_dir / "raw" / "cornell" / "contact-high-school"
    hs_files_names = [
        "README.txt",
        "DATA-DESCRIPTION.txt",
        "contact-high-school-nverts.txt.gz",
        "contact-high-school-simplices.txt.gz",
        "contact-high-school-times.txt.gz",
    ]
    hs_raw_files = [
        download_if_needed(f"{SCHOLP_BASE}/contact-high-school/{fn}", hs_dir / fn, skip_download=args.skip_download)
        for fn in hs_files_names
    ]
    hs_data, hs_meta = build_cornell_contact_hs_top1050(hs_dir)
    hs_out = data_dir / "cornell_contact_high_school_top1050.json"
    write_json(hs_out, hs_data)
    hs_entry = verify_and_summarize(
        hs_out,
        hs_data,
        dataset_id="cornell_contact_high_school_top1050",
        title="Cornell contact-high-school (Top-1050 Polygon LCC)",
        domain="social_contact_cornell_scholp",
        source_paper="Benson et al. (PNAS 2018, ScHoLP-Data) / Mastrandrea et al. (PLOS ONE 2015, SocioPatterns)",
        source_urls=[
            f"{SCHOLP_BASE}/contact-high-school/{fn}" for fn in hs_files_names
        ] + ["https://github.com/arbenson/ScHoLP-Data"],
        license_str="Public academic research dataset (Cornell ScHoLP-Data / SocioPatterns)",
        raw_files=hs_raw_files,
        xy_freeze_policy="deterministic_spectral_fr_starrize_oneshot",
        xy_freeze_params={"iterations": 120, "scale": 15.0, "rng_seed": None},
        extraction_rule=(
            "Deduplicate timestamped simplices into unique vertex sets, keep polygonal simplices (|V_e| >= 3), "
            "sort deterministically by (-frequency, -|V_e|, sorted_vertex_tuple), take top 1,050 hyperedges, "
            "and extract the largest connected component (LCC; yields 1,050 edges, 300 vertices, 1,050 faces)."
        ),
        extra_meta=hs_meta,
    )
    datasets_manifest["cornell_contact_high_school_top1050"] = hs_entry
    print(
        f"[OK] cornell_contact_high_school_top1050: V={hs_entry['vertex_count']}, E={hs_entry['hyperedge_count']}, "
        f"faces={hs_entry['faces']}, |C|={hs_entry['overlap_count']}, omega={hs_entry['clique_lower_bound']}, "
        f"K_dsatur={hs_entry['dsatur_upper_bound']} ({time.perf_counter() - t0:.1f}s)",
        flush=True,
    )

    # 3b. Cornell ScHoLP-Data: email-Enron (all unique simplices, zero subsetting)
    t0 = time.perf_counter()
    enron_dir = data_dir / "raw" / "cornell" / "email-Enron"
    enron_files_names = [
        "README.txt",
        "DATA-DESCRIPTION.txt",
        "email-Enron-node-labels.txt.gz",
        "email-Enron-nverts.txt.gz",
        "email-Enron-simplices.txt.gz",
        "email-Enron-times.txt.gz",
    ]
    enron_raw_files = [
        download_if_needed(f"{SCHOLP_BASE}/email-Enron/{fn}", enron_dir / fn, skip_download=args.skip_download)
        for fn in enron_files_names
    ]
    enron_data, enron_meta = build_cornell_email_enron_full(enron_dir)
    enron_out = data_dir / "cornell_email_enron_full.json"
    write_json(enron_out, enron_data)
    enron_entry = verify_and_summarize(
        enron_out,
        enron_data,
        dataset_id="cornell_email_enron_full",
        title="Cornell email-Enron (Full Unique Hyperedges)",
        domain="communication_cornell_scholp",
        source_paper="Benson et al. (PNAS 2018, ScHoLP-Data) / CMU Enron Email Corpus",
        source_urls=[
            f"{SCHOLP_BASE}/email-Enron/{fn}" for fn in enron_files_names
        ] + ["https://github.com/arbenson/ScHoLP-Data"],
        license_str="Public academic research dataset (Cornell ScHoLP-Data / CMU Enron Corpus)",
        raw_files=enron_raw_files,
        xy_freeze_policy="deterministic_spectral_fr_starrize_oneshot",
        xy_freeze_params={"iterations": 120, "scale": 15.0, "rng_seed": None},
        extraction_rule=(
            "Deduplicate all 10,883 timestamped simplices into all 1,512 unique hyperedges in first-occurrence order "
            "(single connected component, zero subsetting/filtering)."
        ),
        extra_meta=enron_meta,
    )
    datasets_manifest["cornell_email_enron_full"] = enron_entry
    print(
        f"[OK] cornell_email_enron_full: V={enron_entry['vertex_count']}, E={enron_entry['hyperedge_count']}, "
        f"faces={enron_entry['faces']}, |C|={enron_entry['overlap_count']}, omega={enron_entry['clique_lower_bound']}, "
        f"K_dsatur={enron_entry['dsatur_upper_bound']} ({time.perf_counter() - t0:.1f}s)",
        flush=True,
    )

    manifest_payload = {
        "schema_version": 1,
        "experiment_id": EXPERIMENT_ID,
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "regularization": REG,
        "coordinate_freeze_rule": (
            "Preserve published 2D XY verbatim when available in HGPolyVis .er sources; "
            "otherwise apply deterministic one-shot spectral + Fruchterman-Reingold + starrize "
            "2D freezing (zero random state) before any Z-layer optimization."
        ),
        "datasets": datasets_manifest,
        "unavailable_candidates": [
            {
                "candidate": "HGPolyVis / DBLP IEEE TOC (2022) (|E|=1,000, Oliver et al. 2024 Table 1)",
                "status": "unavailable_not_published",
                "checked_urls": [
                    "https://github.com/peterdanieloliver/HGPolyVis (main branch ba8868b1b0 and full 21-commit git history)",
                    "https://github.com/peterdanieloliver/HGPolyVis-Lite- (main branch)",
                    "https://api.github.com/users/peterdanieloliver/repos",
                ],
                "reason": (
                    "Exhaustive inspection of all 21 commits in peterdanieloliver/HGPolyVis and all files in "
                    "peterdanieloliver/HGPolyVis-Lite- confirmed that no TOC (2022) .er or .csv dataset was "
                    "ever published. HEAD main contains 9 .er files all with |E| <= 947; however, git history "
                    "commits 36475f4a2a and 9ac6f50ef8 preserve 4 published |E| >= 1,000 .er datasets "
                    "(TVCG 2013-2020 primal & dual, TPAMI 2013-2020 dual, TVCG 2015-2017 dual), all of which "
                    "were retrieved and frozen verbatim."
                ),
            }
        ],
        "evaluated_not_selected_candidates": [
            {
                "candidate": "Cornell ScHoLP-Data: NDC-classes (full unique, |V|=1,161, |E|=1,088, faces=750)",
                "source_url": "https://github.com/arbenson/ScHoLP-Data/tree/master/NDC-classes",
                "observed_metrics": {"|C|": 34140, "omega": 169, "K_dsatur": 170},
                "reason": (
                    "High-arity drug-class hyperedges (max_arity=24) create a 169-clique overlap core in 2D "
                    "(|C|*K ~ 5.8M canopy table entries), making multi-seed 20,000-iter + 2x2 ablation runs "
                    "disproportionately heavy compared with contact-high-school (omega=36) and email-Enron (omega=85)."
                ),
            },
            {
                "candidate": "Cornell ScHoLP-Data: NDC-substances (top-1300 LCC, |V|=1,342, |E|=1,261)",
                "source_url": "https://github.com/arbenson/ScHoLP-Data/tree/master/NDC-substances",
                "observed_metrics": {"|C|": 233830, "K_dsatur": 383},
                "reason": (
                    "Extreme 2D polygon overlap density (|C|=233,830, K_dsatur=383) exceeds practical Canopy Table "
                    "memory/time budget for multi-seed benchmarking."
                ),
            },
            {
                "candidate": "Cornell ScHoLP-Data: contact-high-school (all |V_e|>=3, |V|=317, |E|=2,320)",
                "source_url": "https://github.com/arbenson/ScHoLP-Data/tree/master/contact-high-school",
                "observed_metrics": {"|C|": 136420, "omega": 78, "K_dsatur": 79},
                "reason": (
                    "All-2,320 polygonal simplices produce |C|=136,420 overlaps; deterministically selecting "
                    "top-1,050 highest-frequency polygonal simplices LCC yields a clean, tractable |E|=1,050, "
                    "faces=1,050, |C|=21,443, K_dsatur=36 benchmark."
                ),
            },
        ],
        "elapsed_seconds": time.perf_counter() - t_start,
    }

    manifest_path = data_dir / "datasets_manifest.json"
    write_json(manifest_path, manifest_payload)
    print(f"\n[DONE] Wrote manifest: {manifest_path} (total {manifest_payload['elapsed_seconds']:.1f}s)", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
