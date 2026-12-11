"""Multilevel XY initialization v2 (`multilevel_init_v2`) for scale-fair 2.5D co-optimization.

Resolves the four failure modes observed in `experiments/free_xy_coopt_01/multilevel_init.py`:
  1. Adaptive R1 gate (`diagnose_regime_and_gate`): skips from-scratch re-layout
     and returns the input XY intact on sparse / quasi-planar inputs (`dblp_tpami`,
     `dblp_tor_2020`, etc.), guaranteeing zero span/overlap inflation.
  2. Core-Aware Packing (decoupling absolute scale from relative geometry):
     removes absolute `target_span=core_span` squeezing, allocates spatial budget
     from total target face area and target fill density (`fill in [0.8, 1.8]`),
     and packs isolated/pendant/outlier components compactly (`Out.Exp <= 3.0x`).
  3. Sublinear target radii `r_e^* = r0 * (k_e / 3)^beta` (`beta in [0.25, 0.35]`):
     prevents area explosion on giant hyperedges (`k_e >= 20`, e.g., 50-75 vertex
     faces in `masuta`) while preserving minimum visible area for small faces and
     pushing enclosed small faces outside giant faces (`FI` suppression).
  4. 4-category structural pair handling:
       - `0-shared`: effective-radius/BBox repulsion + giant-face enclosure ejection.
       - `1-2 shared` (low face-degree hub <= 6): angle-bounded hinge unfolding.
       - `1-2 shared` (high face-degree hub > 6) and `>=3 shared`: delegated to Z
         layer separation without needle-distorting XY pushes.
  5. 100% node/hyperedge/membership preservation and non-self-crossing polygon
     guarantees (`safe_starrize` / `simple_ring_non_crossing`).
"""

from __future__ import annotations

from collections import Counter, defaultdict, deque
import copy
from dataclasses import dataclass
import heapq
import math
import time
from typing import Any, Mapping

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh
from scipy.spatial import cKDTree
import shapely
from shapely import STRtree
from shapely.geometry import Polygon

from experiments.coopt_v3_01.stress_majorization_25d import (
    StressMajorization25DConfig,
    enforce_min_distance,
    fast_signed_area,
    is_valid_simple_face,
    layer_aware_stress_majorization,
    repair_faces_non_crossing,
)
from solve_layers import dsatur_coloring


@dataclass(frozen=True)
class MultilevelV2Config:
    """Configuration for `multilevel_init_v2` and `diagnose_regime_and_gate`."""

    # Adaptive R1 gate thresholds
    r1_max_ov0: int = 5
    r1_max_ov0_ratio: float = 0.05
    r1_max_k_ratio: float = 1.65
    r1_zero_ov0_max_k_ratio: float = 1.80
    # Coarsening hierarchy
    coarsen_target_nodes: int = 48
    coarsen_max_levels: int = 10
    # Sublinear target radius r_e^* = r0 * (k_e / 3)^beta
    beta_radius: float = 0.30
    min_radius_ratio: float = 0.85
    # Core-Aware Packing & Fill density target
    target_fill_lo: float = 0.80
    target_fill_hi: float = 1.80
    target_fill_init: float = 1.20
    max_outlier_expansion: float = 2.60
    pack_margin_ratio: float = 0.85
    # 4-way structural pair handling
    low_hub_max_deg: int = 6
    repulsion_weight: float = 1.75
    enclosure_push_weight: float = 3.00
    hinge_weight: float = 0.72
    hinge_min_angle_deg: float = 48.0
    # Candidates & fill-control polish
    n_candidates: int = 1
    enable_fill_stress_polish: bool = True
    fill_polish_iters: int = 12
    # Validity guardrails
    min_dist_span_frac: float = 1.8e-3
    max_repair_passes: int = 10
    preserve_order: bool = False
    allow_input_fallback: bool = True


def _merge_config(config: MultilevelV2Config | Mapping[str, Any] | None) -> MultilevelV2Config:
    if config is None:
        return MultilevelV2Config()
    if isinstance(config, MultilevelV2Config):
        return config
    if isinstance(config, Mapping):
        valid_fields = {f for f in MultilevelV2Config.__dataclass_fields__}
        filtered = {k: v for k, v in config.items() if k in valid_fields}
        return MultilevelV2Config(**filtered)
    raise TypeError(f"Unsupported config type: {type(config)!r}")


@dataclass
class _CoarseLevel:
    n_nodes: int
    node_weights: np.ndarray
    edges: list[np.ndarray]
    edge_weights: np.ndarray
    fine_n: int
    fine_edges: list[np.ndarray]
    fine_to_coarse: np.ndarray
    coarse_to_fine: list[list[int]]
    pendant_attachments: list[tuple[int, int, int]]


# ---------------------------------------------------------------------------
# Scale, Validity, Overlap, and Topological Lower-Bound Diagnostics
# ---------------------------------------------------------------------------

def _parse_payload(data: dict) -> tuple[list[dict], list[dict], np.ndarray, list[list[int]], list[list]]:
    nodes = list(data.get("nodes", []))
    hyperedges = list(data.get("hyperedges", []))
    id_to_idx: dict = {}
    xy = np.zeros((len(nodes), 2), dtype=np.float64)
    for i, node in enumerate(nodes):
        nid = node["id"]
        if nid in id_to_idx:
            raise ValueError(f"Duplicate node ID: {nid}")
        id_to_idx[nid] = i
        xy[i, 0] = float(node.get("x", 0.0))
        xy[i, 1] = float(node.get("y", 0.0))

    raw_edge_node_lists: list[list] = []
    unique_edge_indices: list[list[int]] = []
    for edge in hyperedges:
        raw_ids = list(edge["nodes"])
        missing = [u for u in raw_ids if u not in id_to_idx]
        if missing:
            raise ValueError(f"Edge {edge.get('id')} references missing nodes: {set(missing)}")
        raw_edge_node_lists.append(raw_ids)
        unique_edge_indices.append([id_to_idx[u] for u in dict.fromkeys(raw_ids)])
    return nodes, hyperedges, xy, unique_edge_indices, raw_edge_node_lists


def _compute_geometry_metrics(xy: np.ndarray, members: list[np.ndarray], face_indices: list[int]) -> dict[str, float]:
    if len(xy) == 0:
        return {
            "bbox_w": 0.0,
            "bbox_h": 0.0,
            "bbox_area": 0.0,
            "diag": 0.0,
            "span": 0.0,
            "core_span": 0.0,
            "outlier_expansion_ratio": 1.0,
            "sum_poly_area": 0.0,
            "fill": 0.0,
            "med_area_norm": 0.0,
            "p10_area_norm": 0.0,
        }
    lo = xy.min(axis=0)
    hi = xy.max(axis=0)
    w = float(hi[0] - lo[0])
    h = float(hi[1] - lo[1])
    span = max(w, h, 1e-12)
    diag = math.hypot(w, h)
    bbox_area = max(w * h, 1e-12)
    q5x, q95x = [float(v) for v in np.percentile(xy[:, 0], [5.0, 95.0])]
    q5y, q95y = [float(v) for v in np.percentile(xy[:, 1], [5.0, 95.0])]
    core_span = max(q95x - q5x, q95y - q5y)
    if core_span <= 1e-12:
        core_span = span
    out_exp = span / max(core_span, 1e-12)

    areas = [abs(fast_signed_area(xy[members[fi]])) for fi in face_indices]
    sum_area = float(sum(areas))
    fill = sum_area / bbox_area if areas else 0.0
    d2 = max(diag * diag, 1e-12)
    med_an = float(np.median(areas)) / d2 if areas else 0.0
    p10_an = float(np.percentile(areas, 10)) / d2 if areas else 0.0
    return {
        "bbox_w": w,
        "bbox_h": h,
        "bbox_area": bbox_area,
        "diag": diag,
        "span": span,
        "core_span": core_span,
        "outlier_expansion_ratio": out_exp,
        "sum_poly_area": sum_area,
        "fill": fill,
        "med_area_norm": med_an,
        "p10_area_norm": p10_an,
    }


def _fast_omega_topo_lb(face_indices: list[int], members: list[np.ndarray], n_nodes: int) -> int:
    n_faces = len(face_indices)
    if n_faces == 0:
        return 0
    if n_faces == 1:
        return 1

    v2f: list[list[int]] = [[] for _ in range(n_nodes)]
    for loc_i, fi in enumerate(face_indices):
        for u in members[fi].tolist():
            v2f[u].append(loc_i)

    pair_cnt: dict[tuple[int, int], int] = defaultdict(int)
    for flist in v2f:
        k = len(flist)
        if k < 2:
            continue
        for i in range(k):
            a = flist[i]
            for j in range(i + 1, k):
                b = flist[j]
                key = (a, b) if a < b else (b, a)
                pair_cnt[key] += 1

    adj3: list[set[int]] = [set() for _ in range(n_faces)]
    for (a, b), c in pair_cnt.items():
        if c >= 3:
            adj3[a].add(b)
            adj3[b].add(a)

    best_clq = 1
    for seed in sorted(range(n_faces), key=lambda i: (-len(adj3[i]), i)):
        if len(adj3[seed]) + 1 <= best_clq:
            break
        cands = set(adj3[seed])
        size = 1
        while size + len(cands) > best_clq and cands:
            v = max(cands, key=lambda u: (len(cands & adj3[u]), len(adj3[u]), -u))
            size += 1
            cands.intersection_update(adj3[v])
        if size > best_clq:
            best_clq = size

    hot_v = [u for u in range(n_nodes) if len(v2f[u]) >= 3]
    pair_bundle_max = 0
    if len(hot_v) >= 2:
        f_sets = [set(v2f[u]) for u in hot_v]
        for i in range(len(hot_v)):
            si = f_sets[i]
            if len(si) <= pair_bundle_max:
                continue
            for j in range(i + 1, len(hot_v)):
                q = len(si & f_sets[j])
                if q > pair_bundle_max:
                    pair_bundle_max = q
    bundle_lb = (pair_bundle_max + 1) // 2 if pair_bundle_max >= 3 else 1
    return max(best_clq, bundle_lb, 1)


def _fast_dsatur_py(n_vertices: int, pairs: list[tuple[int, int]]) -> np.ndarray:
    """Fast O((V + E) log V) DSatur coloring in pure Python as native fallback."""
    if n_vertices <= 0:
        return np.zeros(0, dtype=np.int32)
    adj: list[list[int]] = [[] for _ in range(n_vertices)]
    for a, b in pairs:
        if a != b:
            adj[a].append(b)
            adj[b].append(a)
    colors = np.full(n_vertices, -1, dtype=np.int32)
    nbr_colors: list[set[int]] = [set() for _ in range(n_vertices)]
    deg = [len(adj[i]) for i in range(n_vertices)]
    heap = [(-0, -deg[i], i) for i in range(n_vertices)]
    heapq.heapify(heap)
    colored = 0
    while colored < n_vertices and heap:
        neg_sat, _neg_d, u = heapq.heappop(heap)
        if colors[u] != -1:
            continue
        if -neg_sat != len(nbr_colors[u]):
            continue
        used = nbr_colors[u]
        c = 0
        while c in used:
            c += 1
        colors[u] = c
        colored += 1
        for w in adj[u]:
            if colors[w] == -1 and c not in nbr_colors[w]:
                nbr_colors[w].add(c)
                heapq.heappush(heap, (-len(nbr_colors[w]), -deg[w], w))
    return colors


def _fast_overlap_and_dsatur(
    xy: np.ndarray,
    members: list[np.ndarray],
    face_indices: list[int],
    face_sets: list[set[int]],
    min_area: float,
) -> dict[str, Any]:
    """Fast unique undirected overlap extraction + DSatur coloring."""
    n_faces = len(face_indices)
    if n_faces == 0:
        return {
            "invalid_faces": 0,
            "ov_total": 0,
            "ov0": 0,
            "dsatur_K": 0,
            "layers_local": np.zeros(0, dtype=np.int32),
            "overlap_pairs_local": [],
        }

    lo = xy.min(axis=0)
    hi = xy.max(axis=0)
    span = float(max(hi[0] - lo[0], hi[1] - lo[1], 1.0))
    area_tol = max(1e-18, min(1e-9, 1e-12 * span * span))

    fi_to_local = {fi: idx for idx, fi in enumerate(face_indices)}
    invalid_faces = 0
    ov_pairs_local: list[tuple[int, int]] = []
    ov0 = 0
    used_native = False

    try:
        from native.coopt_25d import dsatur_coloring_native, extract_overlaps_native, is_native_available

        if is_native_available(auto_build=False):
            valid_eids: list[int] = []
            offsets: list[int] = [0]
            nodes_l: list[np.ndarray] = []
            for fi in face_indices:
                m = members[fi]
                if not is_valid_simple_face(xy[m], min_area):
                    invalid_faces += 1
                    continue
                valid_eids.append(fi)
                nodes_l.append(m.astype(np.int32, copy=False))
                offsets.append(offsets[-1] + len(m))
            if len(valid_eids) >= 2:
                fo = np.asarray(offsets, dtype=np.int32)
                fn = np.concatenate(nodes_l).astype(np.int32, copy=False)
                fe = np.asarray(valid_eids, dtype=np.int32)
                ov = extract_overlaps_native(xy[:, 0], xy[:, 1], fo, fn, fe, area_tol=area_tol, auto_build=False)
                seen: set[tuple[int, int]] = set()
                for ea, eb in ov:
                    ia, ib = int(ea), int(eb)
                    if ia == ib:
                        continue
                    la = fi_to_local[ia]
                    lb = fi_to_local[ib]
                    pair = (la, lb) if la < lb else (lb, la)
                    if pair in seen:
                        continue
                    seen.add(pair)
                    ov_pairs_local.append(pair)
                    if not (face_sets[ia] & face_sets[ib]):
                        ov0 += 1
            colors = dsatur_coloring_native(n_faces, ov_pairs_local, auto_build=False)
            if isinstance(colors, dict):
                layers_local = np.array([int(colors.get(i, 0)) for i in range(n_faces)], dtype=np.int32)
            else:
                layers_local = np.asarray(colors, dtype=np.int32).ravel()
            dsatur_k = int(layers_local.max()) + 1 if len(layers_local) > 0 else 0
            used_native = True
    except Exception:
        used_native = False

    if not used_native:
        raw_polys = [Polygon(xy[members[fi]]) for fi in face_indices]
        arr_all = np.asarray(raw_polys, dtype=object)
        valid_mask = shapely.is_valid(arr_all) & (~shapely.is_empty(arr_all)) & (shapely.area(arr_all) > min_area)
        invalid_faces = int(n_faces - np.count_nonzero(valid_mask))
        valid_idx = np.flatnonzero(valid_mask)
        if len(valid_idx) >= 2:
            arr = arr_all[valid_idx]
            left, right = STRtree(arr).query(arr, predicate="intersects")
            keep = left < right
            left, right = left[keep], right[keep]
            if len(left):
                areas = shapely.area(shapely.intersection(arr[left], arr[right]))
                hits = np.flatnonzero(areas > area_tol)
                for k_i in hits:
                    la = int(valid_idx[int(left[k_i])])
                    lb = int(valid_idx[int(right[k_i])])
                    pair = (la, lb) if la < lb else (lb, la)
                    ov_pairs_local.append(pair)
                    if not (face_sets[face_indices[la]] & face_sets[face_indices[lb]]):
                        ov0 += 1
        layers_local = _fast_dsatur_py(n_faces, ov_pairs_local)
        dsatur_k = int(layers_local.max()) + 1 if len(layers_local) > 0 else 0

    return {
        "invalid_faces": int(invalid_faces),
        "ov_total": int(len(ov_pairs_local)),
        "ov0": int(ov0),
        "dsatur_K": int(dsatur_k),
        "layers_local": layers_local,
        "overlap_pairs_local": ov_pairs_local,
    }


def diagnose_regime_and_gate(
    data: dict,
    config: MultilevelV2Config | Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    """Diagnose input hypergraph regime (R1-R4) and decide whether to skip from-scratch re-layout."""
    t0 = time.perf_counter()
    cfg = _merge_config(config)
    nodes, hyperedges, xy, unique_edge_indices, _ = _parse_payload(data)
    n_nodes = len(nodes)
    members = [np.asarray(u, dtype=int) for u in unique_edge_indices]
    face_indices = [ei for ei, m in enumerate(members) if len(m) >= 3]
    face_sets = [set(u) for u in unique_edge_indices]

    if not face_indices:
        return {
            "regime": "R1",
            "gate_action": "skip_keep_input",
            "skip_from_scratch": True,
            "ov_total": 0,
            "ov0": 0,
            "ov0_ratio": 0.0,
            "dsatur_K": 0,
            "omega_topo": 0,
            "k_to_omega_ratio": 1.0,
            "invalid_faces_input": 0,
            "fill_input": 0.0,
            "med_area_norm_input": 0.0,
            "outlier_expansion_input": 1.0,
            "max_face_k": 0,
            "giant_face_count": 0,
            "high_deg_hub_count": 0,
            "diag_s": round(time.perf_counter() - t0, 6),
        }

    geom = _compute_geometry_metrics(xy, members, face_indices)
    min_area = max(1e-18, min(1e-10, 1e-11 * geom["span"] * geom["span"]))
    ov_info = _fast_overlap_and_dsatur(xy, members, face_indices, face_sets, min_area)
    omega_topo = _fast_omega_topo_lb(face_indices, members, n_nodes)

    ov_total = ov_info["ov_total"]
    ov0 = ov_info["ov0"]
    ov0_ratio = float(ov0) / float(max(ov_total, 1))
    dsatur_k = ov_info["dsatur_K"]
    k_ratio = float(dsatur_k) / float(max(omega_topo, 1))
    invalid_in = ov_info["invalid_faces"]

    face_ks = [len(members[fi]) for fi in face_indices]
    max_face_k = max(face_ks)
    giant_face_count = sum(1 for k in face_ks if k >= 20)
    vdeg = np.zeros(n_nodes, dtype=np.int32)
    for fi in face_indices:
        for u in members[fi].tolist():
            vdeg[u] += 1
    high_deg_hub_count = int(np.count_nonzero(vdeg > cfg.low_hub_max_deg))

    is_r1 = (invalid_in == 0) and (
        (ov0 <= cfg.r1_max_ov0 and ov0_ratio <= cfg.r1_max_ov0_ratio and k_ratio <= cfg.r1_max_k_ratio)
        or (ov0 == 0 and k_ratio <= cfg.r1_zero_ov0_max_k_ratio)
    )

    if is_r1:
        regime = "R1"
        gate_action = "skip_keep_input"
    elif max_face_k >= 30 or (giant_face_count >= 5 and high_deg_hub_count >= 30):
        regime = "R4"
        gate_action = "run_multilevel"
    elif ov0 >= 500 and (ov0_ratio >= 0.70 or k_ratio >= 5.0):
        regime = "R3"
        gate_action = "run_multilevel"
    else:
        regime = "R2"
        gate_action = "run_multilevel"

    return {
        "regime": regime,
        "gate_action": gate_action,
        "skip_from_scratch": bool(is_r1),
        "ov_total": int(ov_total),
        "ov0": int(ov0),
        "ov0_ratio": round(ov0_ratio, 6),
        "dsatur_K": int(dsatur_k),
        "omega_topo": int(omega_topo),
        "k_to_omega_ratio": round(k_ratio, 4),
        "invalid_faces_input": int(invalid_in),
        "fill_input": round(geom["fill"], 6),
        "med_area_norm_input": round(geom["med_area_norm"], 8),
        "outlier_expansion_input": round(geom["outlier_expansion_ratio"], 4),
        "max_face_k": int(max_face_k),
        "giant_face_count": int(giant_face_count),
        "high_deg_hub_count": int(high_deg_hub_count),
        "diag_s": round(time.perf_counter() - t0, 6),
    }


# ---------------------------------------------------------------------------
# Coarsening, Spectral Embedding, and 4-Way Structural Untangling
# ---------------------------------------------------------------------------

def _connected_components(n_nodes: int, edge_unique_lists: list[list[int]]) -> list[list[int]]:
    adj: list[list[int]] = [[] for _ in range(n_nodes)]
    for mem in edge_unique_lists:
        if len(mem) >= 2:
            r = mem[0]
            for v in mem[1:]:
                adj[r].append(v)
                adj[v].append(r)
    visited = [False] * n_nodes
    comps: list[list[int]] = []
    for start in range(n_nodes):
        if visited[start]:
            continue
        q = deque([start])
        visited[start] = True
        comp: list[int] = []
        while q:
            u = q.popleft()
            comp.append(u)
            for w in adj[u]:
                if not visited[w]:
                    visited[w] = True
                    q.append(w)
        comps.append(sorted(comp))
    comps.sort(key=lambda c: (-len(c), c[0]))
    return comps


def _dedup_hyperedges(edges: list[np.ndarray], edge_weights: np.ndarray) -> tuple[list[np.ndarray], np.ndarray]:
    grouped: dict[tuple[int, ...], float] = {}
    for idx, e in enumerate(edges):
        if len(e) < 2:
            continue
        key = tuple(sorted(set(int(v) for v in e)))
        if len(key) < 2:
            continue
        grouped[key] = grouped.get(key, 0.0) + float(edge_weights[idx])
    out_edges = [np.asarray(k, dtype=int) for k in grouped.keys()]
    out_weights = np.asarray(list(grouped.values()), dtype=float)
    return out_edges, out_weights


def _contract_twins_and_pendants(
    n_nodes: int,
    node_weights: np.ndarray,
    edges: list[np.ndarray],
    edge_weights: np.ndarray,
) -> _CoarseLevel | None:
    inc: list[list[int]] = [[] for _ in range(n_nodes)]
    for ei, e in enumerate(edges):
        for u in e:
            inc[int(u)].append(ei)

    sig_groups: dict[tuple[int, ...], list[int]] = defaultdict(list)
    for u in range(n_nodes):
        sig_groups[tuple(sorted(inc[u]))].append(u)

    pendant_of_edge: dict[int, list[int]] = defaultdict(list)
    non_pendant_in_edge = [0] * len(edges)
    for ei, e in enumerate(edges):
        for u in e:
            if len(inc[int(u)]) > 1:
                non_pendant_in_edge[ei] += 1

    is_pendant = [False] * n_nodes
    for u in range(n_nodes):
        if len(inc[u]) == 1:
            ei = inc[u][0]
            if non_pendant_in_edge[ei] >= 1:
                is_pendant[u] = True
                pendant_of_edge[ei].append(u)

    fine_to_coarse = np.full(n_nodes, -1, dtype=int)
    coarse_to_fine: list[list[int]] = []
    coarse_weights: list[float] = []
    for _sig, group in sig_groups.items():
        non_p = [u for u in group if not is_pendant[u]]
        if not non_p:
            continue
        cid = len(coarse_to_fine)
        coarse_to_fine.append(non_p)
        coarse_weights.append(float(sum(node_weights[u] for u in non_p)))
        for u in non_p:
            fine_to_coarse[u] = cid

    for u in range(n_nodes):
        if fine_to_coarse[u] == -1 and not is_pendant[u]:
            cid = len(coarse_to_fine)
            coarse_to_fine.append([u])
            coarse_weights.append(float(node_weights[u]))
            fine_to_coarse[u] = cid

    pendant_attachments: list[tuple[int, int, int]] = []
    for ei, plist in pendant_of_edge.items():
        host_c = -1
        for u in edges[ei]:
            cu = int(fine_to_coarse[int(u)])
            if cu >= 0:
                host_c = cu
                break
        if host_c < 0:
            u0 = plist[0]
            host_c = len(coarse_to_fine)
            coarse_to_fine.append([u0])
            coarse_weights.append(float(node_weights[u0]))
            fine_to_coarse[u0] = host_c
            plist = plist[1:]
        for u in plist:
            fine_to_coarse[u] = host_c
            coarse_weights[host_c] += float(node_weights[u])
            pendant_attachments.append((int(u), int(host_c), int(ei)))

    n_coarse = len(coarse_to_fine)
    if n_coarse >= max(n_nodes - 2, int(0.88 * n_nodes)):
        return None

    mapped_edges = [np.asarray([fine_to_coarse[int(u)] for u in e], dtype=int) for e in edges]
    c_edges, c_weights = _dedup_hyperedges(mapped_edges, edge_weights)
    return _CoarseLevel(
        n_nodes=n_coarse,
        node_weights=np.asarray(coarse_weights, dtype=float),
        edges=c_edges,
        edge_weights=c_weights,
        fine_n=n_nodes,
        fine_edges=edges,
        fine_to_coarse=fine_to_coarse,
        coarse_to_fine=coarse_to_fine,
        pendant_attachments=pendant_attachments,
    )


def _heavy_edge_coarsen_step(
    n_nodes: int,
    node_weights: np.ndarray,
    edges: list[np.ndarray],
    edge_weights: np.ndarray,
) -> _CoarseLevel | None:
    if n_nodes <= 4:
        return None
    pair_score: dict[tuple[int, int], float] = defaultdict(float)
    deg = np.zeros(n_nodes, dtype=float)
    for ei, e in enumerate(edges):
        k = len(e)
        if k < 2:
            continue
        ew = float(edge_weights[ei])
        w_eff = ew / (1.0 + 0.05 * max(0, k - 16))
        for u in e:
            deg[int(u)] += w_eff
        if k <= 24:
            w_pair = w_eff / float(k - 1)
            for i in range(k):
                u = int(e[i])
                for j in range(i + 1, k):
                    v = int(e[j])
                    if u != v:
                        key = (u, v) if u < v else (v, u)
                        pair_score[key] += w_pair
        else:
            strides = (1, 2, max(3, k // 4), max(4, k // 3))
            w_large = w_eff / float(len(strides))
            for i in range(k):
                u = int(e[i])
                for s in strides:
                    v = int(e[(i + s) % k])
                    if u != v:
                        key = (u, v) if u < v else (v, u)
                        pair_score[key] += w_large

    if not pair_score:
        return None

    scored_pairs: list[tuple[float, int, int]] = []
    for (u, v), raw in pair_score.items():
        denom = math.sqrt(max(deg[u], 1e-9) * max(deg[v], 1e-9))
        wb = 1.0 / (1.0 + 0.16 * abs(node_weights[u] - node_weights[v]))
        scored_pairs.append((raw / denom * wb, u, v))
    scored_pairs.sort(key=lambda t: (-t[0], t[1], t[2]))

    matched = [False] * n_nodes
    fine_to_coarse = np.full(n_nodes, -1, dtype=int)
    coarse_to_fine: list[list[int]] = []
    coarse_weights: list[float] = []
    for _, u, v in scored_pairs:
        if matched[u] or matched[v]:
            continue
        matched[u] = True
        matched[v] = True
        cid = len(coarse_to_fine)
        fine_to_coarse[u] = cid
        fine_to_coarse[v] = cid
        coarse_to_fine.append([u, v])
        coarse_weights.append(float(node_weights[u] + node_weights[v]))

    for u in range(n_nodes):
        if not matched[u]:
            cid = len(coarse_to_fine)
            fine_to_coarse[u] = cid
            coarse_to_fine.append([u])
            coarse_weights.append(float(node_weights[u]))

    n_coarse = len(coarse_to_fine)
    if n_coarse >= max(n_nodes - 1, int(0.95 * n_nodes)):
        return None

    mapped_edges = [np.asarray([fine_to_coarse[int(u)] for u in e], dtype=int) for e in edges]
    c_edges, c_weights = _dedup_hyperedges(mapped_edges, edge_weights)
    return _CoarseLevel(
        n_nodes=n_coarse,
        node_weights=np.asarray(coarse_weights, dtype=float),
        edges=c_edges,
        edge_weights=c_weights,
        fine_n=n_nodes,
        fine_edges=edges,
        fine_to_coarse=fine_to_coarse,
        coarse_to_fine=coarse_to_fine,
        pendant_attachments=[],
    )


def _sublinear_target_radii(
    faces: list[np.ndarray],
    node_weights: np.ndarray,
    *,
    beta: float,
    min_ratio: float,
    r0: float = 0.65,
) -> np.ndarray:
    """Sublinear face target radius r_e^* = r0 * (k_e / 3)^beta avoiding giant-face explosion."""
    if not faces:
        return np.zeros(0, dtype=float)
    w_face = np.array([max(float(np.sum(node_weights[f])), float(len(f))) for f in faces], dtype=float)
    r = r0 * np.power(np.maximum(w_face / 3.0, 1.0), beta)
    return np.maximum(min_ratio * r0, r)


def _area_budget_rms(target_r: np.ndarray, n_faces: int, fill_target: float) -> float:
    """Compute target coordinate RMS directly from total target polygon area and desired fill."""
    if len(target_r) == 0:
        return 1.2
    # Polygon area for k-gon of radius r is roughly 0.72 * pi * r^2
    total_face_area = float(np.sum(0.72 * math.pi * (target_r ** 2)))
    # Empirical bbox_area / rms^2 is ~ 7.5 for 2D embedded graphs
    rms_area = math.sqrt(max(total_face_area / max(fill_target, 0.25), 1.0) / 7.5)
    return max(rms_area, 0.85 * math.sqrt(max(float(n_faces), 1.0)), 1.2)


def _spectral_embed_area_aware(
    n_nodes: int,
    node_weights: np.ndarray,
    edges: list[np.ndarray],
    edge_weights: np.ndarray,
    *,
    cfg: MultilevelV2Config,
    seed: int = 0,
) -> np.ndarray:
    if n_nodes == 0:
        return np.zeros((0, 2), dtype=float)
    if n_nodes == 1:
        return np.zeros((1, 2), dtype=float)
    if n_nodes == 2:
        return np.array([[-0.6, 0.0], [0.6, 0.0]], dtype=float)

    rows: list[int] = []
    cols: list[int] = []
    vals: list[float] = []
    for ei, e in enumerate(edges):
        k = len(e)
        if k < 2:
            continue
        ew = float(edge_weights[ei])
        if k <= 24:
            w = ew / float(k - 1)
            for i in range(k):
                u = int(e[i])
                for j in range(i + 1, k):
                    v = int(e[j])
                    if u != v:
                        rows.extend((u, v))
                        cols.extend((v, u))
                        vals.extend((w, w))
        else:
            strides = (1, 2, max(3, k // 4), max(4, k // 3), max(5, k // 2))
            w_large = ew / float(len(strides))
            for i in range(k):
                u = int(e[i])
                for s in strides:
                    v = int(e[(i + s) % k])
                    if u != v:
                        rows.extend((u, v))
                        cols.extend((v, u))
                        vals.extend((w_large, w_large))

    faces = [e for e in edges if len(e) >= 3]
    target_r = _sublinear_target_radii(faces, node_weights, beta=cfg.beta_radius, min_ratio=cfg.min_radius_ratio)
    target_rms = _area_budget_rms(target_r, len(faces), cfg.target_fill_init)

    if not vals:
        ang = np.linspace(0.0, 2.0 * math.pi, n_nodes, endpoint=False)
        return np.stack([np.cos(ang), np.sin(ang)], axis=1) * target_rms

    W = sparse.coo_matrix((vals, (rows, cols)), shape=(n_nodes, n_nodes)).tocsr()
    W.sum_duplicates()
    deg = np.asarray(W.sum(axis=1)).ravel()
    deg_inv_sqrt = np.where(deg > 1e-12, 1.0 / np.sqrt(np.maximum(deg, 1e-12)), 0.0)
    D_inv = sparse.diags(deg_inv_sqrt)
    M = D_inv @ W @ D_inv

    coords: np.ndarray | None = None
    if n_nodes <= 140:
        evals, evecs = np.linalg.eigh(M.toarray())
        order = np.argsort(evals)[::-1]
        if n_nodes >= 3:
            coords = evecs[:, order[1:3]].copy()
    else:
        try:
            v0 = np.cos(np.arange(n_nodes, dtype=float) * 1.61803398875 + 0.37 * (seed + 1))
            k_eig = min(4, n_nodes - 1)
            evals, evecs = eigsh(M, k=k_eig, which="LA", v0=v0, tol=1e-4, maxiter=1500)
            order = np.argsort(evals)[::-1]
            d_vec = np.sqrt(np.maximum(deg, 1e-12))
            d_vec /= max(float(np.linalg.norm(d_vec)), 1e-12)
            picked = []
            for idx in order:
                vec = evecs[:, idx]
                if abs(float(np.dot(vec, d_vec))) > 0.96:
                    continue
                picked.append(vec)
                if len(picked) == 2:
                    break
            if len(picked) == 2:
                coords = np.column_stack(picked)
        except Exception:
            coords = None

    if coords is None or not np.isfinite(coords).all():
        ang = np.linspace(0.0, 2.0 * math.pi, n_nodes, endpoint=False)
        coords = np.stack([np.cos(ang), np.sin(ang)], axis=1)
    else:
        coords = coords * deg_inv_sqrt[:, None]

    for col in range(2):
        idx_max = int(np.argmax(np.abs(coords[:, col])))
        if coords[idx_max, col] < 0:
            coords[:, col] = -coords[:, col]
    coords -= np.mean(coords, axis=0)
    rms = float(np.sqrt(np.mean(np.sum(coords * coords, axis=1))))
    if rms < 1e-9:
        ang = np.linspace(0.0, 2.0 * math.pi, n_nodes, endpoint=False)
        coords = np.stack([np.cos(ang), np.sin(ang)], axis=1) * target_rms
    else:
        coords = coords * (target_rms / rms)

    if seed != 0:
        theta = 0.37 * float(seed)
        c_t, s_t = math.cos(theta), math.sin(theta)
        rot = np.array([[c_t, -s_t], [s_t, c_t]], dtype=float)
        coords = coords @ rot.T
    jitter_ang = np.arange(n_nodes, dtype=float) * 2.399963229728653 + 0.13 * seed
    coords += 1e-3 * target_rms * np.stack([np.cos(jitter_ang), np.sin(jitter_ang)], axis=1)
    return coords


_UNIT_TPL_CACHE: dict[int, np.ndarray] = {}


def _get_unit_template(k: int) -> np.ndarray:
    tpl = _UNIT_TPL_CACHE.get(k)
    if tpl is None:
        ang = np.linspace(0.0, 2.0 * math.pi, k, endpoint=False)
        tpl = np.column_stack((np.cos(ang), np.sin(ang)))
        _UNIT_TPL_CACHE[k] = tpl
    return tpl


def _fast_radial_order(faces: list[np.ndarray], pos: np.ndarray) -> list[np.ndarray]:
    out: list[np.ndarray] = []
    px = pos[:, 0]
    py = pos[:, 1]
    for f in faces:
        k = len(f)
        if k == 3:
            i0, i1, i2 = int(f[0]), int(f[1]), int(f[2])
            sa2 = (px[i1] - px[i0]) * (py[i2] - py[i0]) - (py[i1] - py[i0]) * (px[i2] - px[i0])
            out.append(f if sa2 >= 0.0 else f[::-1])
            continue
        fx = px[f]
        fy = py[f]
        cx = float(fx.sum()) / k
        cy = float(fy.sum()) / k
        ang = np.arctan2(fy - cy, fx - cx)
        out.append(f[np.argsort(ang, kind="mergesort")])
    return out


def _classify_shared_pairs_4way_vec(
    faces: list[np.ndarray],
    n_nodes: int,
    low_hub_max_deg: int,
) -> tuple[np.ndarray, dict[str, np.ndarray], dict[str, np.ndarray]]:
    """Vectorized 4-category structural shared-pair partition."""
    m = len(faces)
    empty_h1 = {
        "fa": np.zeros(0, dtype=np.int32),
        "fb": np.zeros(0, dtype=np.int32),
        "v": np.zeros(0, dtype=np.int32),
        "min_ang": np.zeros(0, dtype=np.float64),
    }
    empty_h2 = {
        "fa": np.zeros(0, dtype=np.int32),
        "fb": np.zeros(0, dtype=np.int32),
        "v1": np.zeros(0, dtype=np.int32),
        "v2": np.zeros(0, dtype=np.int32),
    }
    if m < 2:
        return np.zeros(0, dtype=np.int64), empty_h1, empty_h2

    v2f: list[list[int]] = [[] for _ in range(n_nodes)]
    for fi, f in enumerate(faces):
        for u in f.tolist():
            v2f[u].append(fi)
    vdeg = [len(lst) for lst in v2f]

    pair_shared_vs: dict[tuple[int, int], list[int]] = defaultdict(list)
    for u, flist in enumerate(v2f):
        deg_u = len(flist)
        if deg_u < 2:
            continue
        for i in range(deg_u):
            a = flist[i]
            for j in range(i + 1, deg_u):
                b = flist[j]
                key = (a, b) if a < b else (b, a)
                if len(pair_shared_vs[key]) < 3:
                    pair_shared_vs[key].append(u)

    if not pair_shared_vs:
        return np.zeros(0, dtype=np.int64), empty_h1, empty_h2

    m64 = np.int64(m)
    shared_keys = np.sort(
        np.fromiter((np.int64(a) * m64 + np.int64(b) for (a, b) in pair_shared_vs.keys()), dtype=np.int64)
    )

    h1_fa, h1_fb, h1_v, h1_ang = [], [], [], []
    h2_fa, h2_fb, h2_v1, h2_v2 = [], [], [], []
    for (a, b), vs in pair_shared_vs.items():
        if len(vs) == 1:
            v = vs[0]
            if vdeg[v] <= low_hub_max_deg:
                min_deg = min(68.0, max(35.0, 230.0 / float(max(vdeg[v], 2))))
                h1_fa.append(a)
                h1_fb.append(b)
                h1_v.append(v)
                h1_ang.append(math.radians(min_deg))
        elif len(vs) == 2:
            v1, v2 = vs[0], vs[1]
            if max(vdeg[v1], vdeg[v2]) <= low_hub_max_deg:
                h2_fa.append(a)
                h2_fb.append(b)
                h2_v1.append(v1)
                h2_v2.append(v2)
        # len(vs) >= 3 or high-degree hub (> low_hub_max_deg): delegated to Z separation

    h1 = {
        "fa": np.asarray(h1_fa, dtype=np.int32),
        "fb": np.asarray(h1_fb, dtype=np.int32),
        "v": np.asarray(h1_v, dtype=np.int32),
        "min_ang": np.asarray(h1_ang, dtype=np.float64),
    }
    h2 = {
        "fa": np.asarray(h2_fa, dtype=np.int32),
        "fb": np.asarray(h2_fb, dtype=np.int32),
        "v1": np.asarray(h2_v1, dtype=np.int32),
        "v2": np.asarray(h2_v2, dtype=np.int32),
    }
    return shared_keys, h1, h2


def _spatial_untangle_level_v2(
    xy: np.ndarray,
    edges: list[np.ndarray],
    node_weights: np.ndarray,
    *,
    cfg: MultilevelV2Config,
    n_iters: int,
    repulsion_weight: float,
    seed: int = 0,
    is_finest: bool = False,
) -> np.ndarray:
    """Vectorized 4-way structural O(m log m) untangling with sublinear radii, enclosure ejection, and low-hub hinges."""
    n = len(xy)
    if n <= 2 or not edges:
        return xy.copy()

    pos = xy.copy()
    faces = [e for e in edges if len(e) >= 3]
    edges2 = [e for e in edges if len(e) == 2]
    m_faces = len(faces)

    l0 = 0.65
    if m_faces:
        face_k = np.array([len(f) for f in faces], dtype=float)
        ordered_faces = _fast_radial_order(faces, pos)
        face_pt_edge = np.repeat(np.arange(m_faces, dtype=np.intp), face_k.astype(np.intp))
        face_pt_vert = np.concatenate(ordered_faces).astype(np.intp, copy=False)
        target_r = _sublinear_target_radii(
            ordered_faces, node_weights, beta=cfg.beta_radius, min_ratio=cfg.min_radius_ratio, r0=l0
        )
        face_tpl = np.vstack([_get_unit_template(len(f)) for f in ordered_faces])
        # Stronger compact star attraction for giant faces so they don't bloat over the full canvas
        face_k_scale = 1.0 / np.power(np.maximum(face_k / 3.0, 1.0), 0.28)
        shared_keys, h1, h2 = _classify_shared_pairs_4way_vec(ordered_faces, n, cfg.low_hub_max_deg)
        giant_ids = np.flatnonzero(face_k >= 12)
    else:
        face_k = np.zeros(0, dtype=float)
        target_r = np.zeros(0, dtype=float)
        face_pt_edge = np.zeros(0, dtype=np.intp)
        face_pt_vert = np.zeros(0, dtype=np.intp)
        face_tpl = np.zeros((0, 2), dtype=float)
        face_k_scale = np.zeros(0, dtype=float)
        shared_keys = np.zeros(0, dtype=np.int64)
        h1 = {"fa": np.zeros(0, dtype=np.int32), "fb": np.zeros(0, dtype=np.int32), "v": np.zeros(0, dtype=np.int32), "min_ang": np.zeros(0, dtype=np.float64)}
        h2 = {"fa": np.zeros(0, dtype=np.int32), "fb": np.zeros(0, dtype=np.int32), "v1": np.zeros(0, dtype=np.int32), "v2": np.zeros(0, dtype=np.int32)}
        giant_ids = np.zeros(0, dtype=np.intp)

    if edges2:
        e2_u = np.array([int(e[0]) for e in edges2], dtype=np.intp)
        e2_v = np.array([int(e[1]) for e in edges2], dtype=np.intp)
    else:
        e2_u = np.zeros(0, dtype=np.intp)
        e2_v = np.zeros(0, dtype=np.intp)

    vel = np.zeros_like(pos)
    m64 = np.int64(max(m_faces, 1))
    cached_disjoint = np.zeros((0, 2), dtype=int)
    cached_vpairs = np.zeros((0, 2), dtype=int)
    kd_refresh = 4 if m_faces > 300 else 2
    tpl_x = face_tpl[:, 0] if m_faces else np.zeros(0, dtype=float)
    tpl_y = face_tpl[:, 1] if m_faces else np.zeros(0, dtype=float)
    wf_base_face = 1.12 * face_k_scale if m_faces else np.zeros(0, dtype=float)

    for it in range(n_iters):
        if m_faces and n_iters >= 6 and it == (n_iters // 2):
            ordered_faces = _fast_radial_order(ordered_faces, pos)
            face_pt_vert = np.concatenate(ordered_faces).astype(np.intp, copy=False)

        fx_tot = np.zeros(n, dtype=float)
        fy_tot = np.zeros(n, dtype=float)

        if m_faces > 0:
            px_pt = pos[face_pt_vert, 0]
            py_pt = pos[face_pt_vert, 1]
            cx = np.bincount(face_pt_edge, weights=px_pt, minlength=m_faces) / face_k
            cy = np.bincount(face_pt_edge, weights=py_pt, minlength=m_faces) / face_k
            rel_x = px_pt - cx[face_pt_edge]
            rel_y = py_pt - cy[face_pt_edge]

            # Effective face radii
            r_cur_sq = np.bincount(face_pt_edge, weights=rel_x * rel_x + rel_y * rel_y, minlength=m_faces) / face_k
            r_cur = np.sqrt(np.maximum(r_cur_sq, 1e-12))
            eff_r = np.maximum(target_r, np.minimum(2.4 * target_r, r_cur))

            # Compact star template fit using sublinear target_r, with bloat-suppression boost
            a_rot = np.bincount(face_pt_edge, weights=tpl_x * rel_x + tpl_y * rel_y, minlength=m_faces)
            b_rot = np.bincount(face_pt_edge, weights=tpl_x * rel_y - tpl_y * rel_x, minlength=m_faces)
            theta = np.arctan2(b_rot, a_rot)
            r_fit = np.hypot(a_rot, b_rot) / face_k
            r_hi_mult = np.where(face_k >= 20.0, 1.05, 1.22)
            r_use = 0.72 * target_r + 0.28 * np.clip(r_fit, 0.74 * target_r, r_hi_mult * target_r)
            bloat_ratio = np.maximum(0.0, r_cur / np.maximum(target_r, 1e-6) - 1.15)
            wf_face = wf_base_face * (1.0 + np.minimum(2.5, 1.4 * bloat_ratio))
            wf_pt = wf_face[face_pt_edge]

            ct = np.cos(theta)[face_pt_edge]
            st = np.sin(theta)[face_pt_edge]
            rot_x = ct * tpl_x - st * tpl_y
            rot_y = st * tpl_x + ct * tpl_y
            r_pt = r_use[face_pt_edge]
            fx_tot += np.bincount(face_pt_vert, weights=wf_pt * (r_pt * rot_x - rel_x), minlength=n)
            fy_tot += np.bincount(face_pt_vert, weights=wf_pt * (r_pt * rot_y - rel_y), minlength=n)

            # Face-level force accumulator (distributed to vertices via bincount at end)
            ffx_tot = np.zeros(m_faces, dtype=float)
            ffy_tot = np.zeros(m_faces, dtype=float)

            # Category 1: 0-shared repulsion + giant-face enclosure ejection
            if m_faces >= 2:
                if it % kd_refresh == 0:
                    centers = np.column_stack((cx, cy))
                    r_p90 = float(np.percentile(eff_r, 90))
                    query_r = max(2.2 * l0, 2.85 * r_p90)
                    pair_arr = cKDTree(centers).query_pairs(r=query_r, output_type="ndarray")
                    extra_pairs: list[np.ndarray] = []
                    if len(pair_arr) > 0:
                        extra_pairs.append(pair_arr)

                    if len(giant_ids) > 0:
                        for gi in giant_ids.tolist():
                            rg = float(eff_r[gi]) * 1.45
                            hit = np.flatnonzero((np.abs(cx - cx[gi]) <= rg + eff_r) & (np.abs(cy - cy[gi]) <= rg + eff_r))
                            hit = hit[hit != gi]
                            if len(hit):
                                extra_pairs.append(np.column_stack((np.minimum(gi, hit), np.maximum(gi, hit))))

                    if extra_pairs:
                        merged = np.vstack(extra_pairs)
                        keys_all = merged[:, 0].astype(np.int64) * m64 + merged[:, 1].astype(np.int64)
                        uniq_keys, uniq_idx = np.unique(keys_all, return_index=True)
                        merged = merged[uniq_idx]
                        if len(shared_keys) > 0:
                            pos_s = np.searchsorted(shared_keys, uniq_keys)
                            in_b = pos_s < len(shared_keys)
                            is_sh = np.zeros(len(uniq_keys), dtype=bool)
                            is_sh[in_b] = shared_keys[pos_s[in_b]] == uniq_keys[in_b]
                            cached_disjoint = merged[~is_sh]
                        else:
                            cached_disjoint = merged
                    else:
                        cached_disjoint = np.zeros((0, 2), dtype=int)

                if len(cached_disjoint) > 0:
                    fi = cached_disjoint[:, 0]
                    fj = cached_disjoint[:, 1]
                    dx = cx[fi] - cx[fj]
                    dy = cy[fi] - cy[fj]
                    d2 = dx * dx + dy * dy
                    dist = np.sqrt(d2 + 1e-8)
                    min_sep = 1.32 * (eff_r[fi] + eff_r[fj])
                    active = dist < min_sep
                    if np.any(active):
                        fi = fi[active]
                        fj = fj[active]
                        dx = dx[active]
                        dy = dy[active]
                        d2 = d2[active]
                        dist = dist[active]
                        min_sep = min_sep[active]
                        ri = eff_r[fi]
                        rj = eff_r[fj]
                        big_r = np.maximum(ri, rj)
                        small_r = np.minimum(ri, rj)
                        enclosed = (big_r >= 1.35 * small_r) & (dist < 1.02 * big_r)
                        w_pair = np.where(enclosed, repulsion_weight * cfg.enclosure_push_weight, repulsion_weight)
                        near_zero = dist < 1e-4
                        if np.any(near_zero):
                            ang_z = ((fi[near_zero] * 733 + fj[near_zero] * 1423 + seed * 37) % 3600) * (2.0 * math.pi / 3600.0)
                            dx = np.where(near_zero, np.cos(ang_z) * 1e-3, dx)
                            dy = np.where(near_zero, np.sin(ang_z) * 1e-3, dy)
                            dist = np.where(near_zero, 1e-3, dist)
                        contact = w_pair * (min_sep - dist)
                        long_r = 0.22 * w_pair * (min_sep * min_sep) / (d2 + 0.35 * min_sep * min_sep)
                        mag = (contact + long_r) / dist
                        denom = face_k[fi] + face_k[fj]
                        wi = face_k[fj] / denom
                        wj = face_k[fi] / denom
                        ffx_tot += np.bincount(fi, weights=wi * mag * dx, minlength=m_faces) - np.bincount(fj, weights=wj * mag * dx, minlength=m_faces)
                        ffy_tot += np.bincount(fi, weights=wi * mag * dy, minlength=m_faces) - np.bincount(fj, weights=wj * mag * dy, minlength=m_faces)

            # Category 2: Vectorized 1-2 shared (low face-degree hub <= 6) angle-bounded hinge unfolding
            if cfg.hinge_weight > 0.0 and (it % 2 == 0):
                hw = cfg.hinge_weight
                if len(h1["fa"]) > 0:
                    fa = h1["fa"]
                    fb = h1["fb"]
                    vs = h1["v"]
                    vx, vy = pos[vs, 0], pos[vs, 1]
                    ax, ay = cx[fa] - vx, cy[fa] - vy
                    bx, by = cx[fb] - vx, cy[fb] - vy
                    na = np.hypot(ax, ay)
                    nb = np.hypot(bx, by)
                    valid = (na > 1e-6) & (nb > 1e-6)
                    if np.any(valid):
                        fa_v, fb_v = fa[valid], fb[valid]
                        ax_v, ay_v = ax[valid] / na[valid], ay[valid] / na[valid]
                        bx_v, by_v = bx[valid] / nb[valid], by[valid] / nb[valid]
                        dot = np.clip(ax_v * bx_v + ay_v * by_v, -1.0, 1.0)
                        ang = np.arccos(dot)
                        min_a = h1["min_ang"][valid]
                        act = ang < min_a
                        if np.any(act):
                            fa_a, fb_a = fa_v[act], fb_v[act]
                            ax_a, ay_a = ax_v[act], ay_v[act]
                            bx_a, by_a = bx_v[act], by_v[act]
                            cross = ax_a * by_a - ay_a * bx_a
                            sgn = np.where(cross >= 0.0, 1.0, -1.0)
                            strength = hw * (min_a[act] - ang[act]) * 0.55
                            ffx_tot += np.bincount(fa_a, weights=sgn * ay_a * strength, minlength=m_faces)
                            ffy_tot += np.bincount(fa_a, weights=-sgn * ax_a * strength, minlength=m_faces)
                            ffx_tot += np.bincount(fb_a, weights=-sgn * by_a * strength, minlength=m_faces)
                            ffy_tot += np.bincount(fb_a, weights=sgn * bx_a * strength, minlength=m_faces)

                if len(h2["fa"]) > 0:
                    fa = h2["fa"]
                    fb = h2["fb"]
                    v1 = h2["v1"]
                    v2 = h2["v2"]
                    ex = pos[v2, 0] - pos[v1, 0]
                    ey = pos[v2, 1] - pos[v1, 1]
                    el = np.hypot(ex, ey)
                    valid = el > 1e-6
                    if np.any(valid):
                        fa_v, fb_v = fa[valid], fb[valid]
                        nx = -ey[valid] / el[valid]
                        ny = ex[valid] / el[valid]
                        mxe = 0.5 * (pos[v1[valid], 0] + pos[v2[valid], 0])
                        mye = 0.5 * (pos[v1[valid], 1] + pos[v2[valid], 1])
                        sa = (cx[fa_v] - mxe) * nx + (cy[fa_v] - mye) * ny
                        sb = (cx[fb_v] - mxe) * nx + (cy[fb_v] - mye) * ny
                        folded = (sa * sb) > 0.0
                        if np.any(folded):
                            fa_f, fb_f = fa_v[folded], fb_v[folded]
                            nx_f, ny_f = nx[folded], ny[folded]
                            sgn = np.where(sa[folded] >= sb[folded], 1.0, -1.0)
                            push_n = hw * 0.45 * np.minimum(target_r[fa_f], target_r[fb_f]) * sgn
                            ffx_tot += np.bincount(fa_f, weights=nx_f * push_n, minlength=m_faces) - np.bincount(fb_f, weights=nx_f * push_n, minlength=m_faces)
                            ffy_tot += np.bincount(fa_f, weights=ny_f * push_n, minlength=m_faces) - np.bincount(fb_f, weights=ny_f * push_n, minlength=m_faces)

            fnorm = np.hypot(ffx_tot, ffy_tot)
            fcap = np.where(fnorm > 5.5, 5.5 / np.maximum(fnorm, 1e-12), 1.0)
            ffx_tot *= fcap
            ffy_tot *= fcap
            fx_tot += np.bincount(face_pt_vert, weights=ffx_tot[face_pt_edge], minlength=n)
            fy_tot += np.bincount(face_pt_vert, weights=ffy_tot[face_pt_edge], minlength=n)

        if len(e2_u) > 0:
            dx2 = pos[e2_v, 0] - pos[e2_u, 0]
            dy2 = pos[e2_v, 1] - pos[e2_u, 1]
            dist2 = np.hypot(dx2, dy2)
            fac2 = 0.30 * (dist2 - 1.15 * l0) / np.maximum(dist2, 1e-9)
            f2x = fac2 * dx2
            f2y = fac2 * dy2
            fx_tot += np.bincount(e2_u, weights=f2x, minlength=n) - np.bincount(e2_v, weights=f2x, minlength=n)
            fy_tot += np.bincount(e2_u, weights=f2y, minlength=n) - np.bincount(e2_v, weights=f2y, minlength=n)

        # Short-range vertex-vertex repulsion
        if it % kd_refresh == 0:
            cached_vpairs = cKDTree(pos).query_pairs(r=0.45 * l0, output_type="ndarray")
        if len(cached_vpairs) > 0:
            ua = cached_vpairs[:, 0]
            ub = cached_vpairs[:, 1]
            diff_x = pos[ub, 0] - pos[ua, 0]
            diff_y = pos[ub, 1] - pos[ua, 1]
            dist = np.hypot(diff_x, diff_y)
            safe_d = np.where(dist > 1e-9, dist, 1.0)
            ux = np.where(dist > 1e-9, diff_x / safe_d, np.cos((ua * 521 + ub * 991 + seed * 37) * 0.0017))
            uy = np.where(dist > 1e-9, diff_y / safe_d, np.sin((ua * 521 + ub * 991 + seed * 37) * 0.0017))
            push = 0.45 * np.maximum(0.0, 0.45 * l0 - dist)
            fvx = ux * push
            fvy = uy * push
            fx_tot += np.bincount(ub, weights=fvx, minlength=n) - np.bincount(ua, weights=fvx, minlength=n)
            fy_tot += np.bincount(ub, weights=fvy, minlength=n) - np.bincount(ua, weights=fvy, minlength=n)

        mx = float(pos[:, 0].sum()) / n
        my = float(pos[:, 1].sum()) / n
        fx_tot -= 0.0015 * (pos[:, 0] - mx)
        fy_tot -= 0.0015 * (pos[:, 1] - my)

        progress = it / max(1, n_iters - 1)
        lr = 0.36 * (1.0 - 0.60 * progress)
        max_step = (1.15 * l0) * (1.0 - 0.55 * progress)
        vel[:, 0] = 0.42 * vel[:, 0] + lr * fx_tot
        vel[:, 1] = 0.42 * vel[:, 1] + lr * fy_tot
        norms = np.hypot(vel[:, 0], vel[:, 1])
        scale = np.where(norms > max_step, max_step / np.maximum(norms, 1e-12), 1.0)
        pos[:, 0] += vel[:, 0] * scale
        pos[:, 1] += vel[:, 1] * scale

    return pos


def _uncoarsen_step(coarse_xy: np.ndarray, level: _CoarseLevel, *, seed: int = 0) -> np.ndarray:
    fine_n = level.fine_n
    fine_xy = np.zeros((fine_n, 2), dtype=float)
    fine_edges = level.fine_edges

    inc: list[list[int]] = [[] for _ in range(fine_n)]
    n_fe = len(fine_edges)
    fe_lens = np.array([len(e) for e in fine_edges], dtype=np.intp)
    for ei, e in enumerate(fine_edges):
        for u in e.tolist():
            inc[u].append(ei)

    edge_centers = np.zeros((n_fe, 2), dtype=float)
    if n_fe > 0 and int(fe_lens.sum()) > 0:
        flat_e = np.repeat(np.arange(n_fe, dtype=np.intp), fe_lens)
        flat_u = np.concatenate(fine_edges).astype(np.intp, copy=False)
        flat_c = level.fine_to_coarse[flat_u]
        safe_l = np.maximum(fe_lens.astype(float), 1.0)
        edge_centers[:, 0] = np.bincount(flat_e, weights=coarse_xy[flat_c, 0], minlength=n_fe) / safe_l
        edge_centers[:, 1] = np.bincount(flat_e, weights=coarse_xy[flat_c, 1], minlength=n_fe) / safe_l

    comp_center = coarse_xy.sum(axis=0) / len(coarse_xy) if len(coarse_xy) else np.zeros(2, dtype=float)
    pendant_set = {u for u, _, _ in level.pendant_attachments}

    ec_x = edge_centers[:, 0]
    ec_y = edge_centers[:, 1]
    for cid, fine_members in enumerate(level.coarse_to_fine):
        bx = float(coarse_xy[cid, 0])
        by = float(coarse_xy[cid, 1])
        core_members = [u for u in fine_members if u not in pendant_set]
        if not core_members:
            core_members = list(fine_members)
        k = len(core_members)
        if k == 1:
            fine_xy[core_members[0], 0] = bx
            fine_xy[core_members[0], 1] = by
            continue
        if k == 2:
            u, v = core_members[0], core_members[1]
            eu = set(inc[u])
            ev = set(inc[v])
            only_u = eu - ev
            only_v = ev - eu
            dx = 0.0
            dy = 0.0
            if only_u:
                inv_ou = 1.0 / len(only_u)
                dx += sum(float(ec_x[e_i]) for e_i in only_u) * inv_ou - bx
                dy += sum(float(ec_y[e_i]) for e_i in only_u) * inv_ou - by
            if only_v:
                inv_ov = 1.0 / len(only_v)
                dx -= sum(float(ec_x[e_i]) for e_i in only_v) * inv_ov - bx
                dy -= sum(float(ec_y[e_i]) for e_i in only_v) * inv_ov - by
            norm = math.hypot(dx, dy)
            if norm < 1e-8:
                ang = ((u * 2654435761 + v * 2246822519 + seed * 101) % 3600) * (2.0 * math.pi / 3600.0)
                dx, dy = math.cos(ang), math.sin(ang)
            else:
                dx /= norm
                dy /= norm
            delta = 0.22
            fine_xy[u, 0] = bx + delta * dx
            fine_xy[u, 1] = by + delta * dy
            fine_xy[v, 0] = bx - delta * dx
            fine_xy[v, 1] = by - delta * dy
        else:
            shared_edges = inc[core_members[0]]
            if shared_edges:
                inv_se = 1.0 / len(shared_edges)
                ox = bx - sum(float(ec_x[e_i]) for e_i in shared_edges) * inv_se
                oy = by - sum(float(ec_y[e_i]) for e_i in shared_edges) * inv_se
            else:
                ox = bx - float(comp_center[0])
                oy = by - float(comp_center[1])
            norm = math.hypot(ox, oy)
            base_ang = math.atan2(oy, ox) if norm > 1e-8 else (0.71 * cid + 0.19 * seed)
            spread = min(1.4, 0.32 * (k - 1))
            r_arc = min(0.42, 0.15 * math.sqrt(float(k)))
            for j, u in enumerate(core_members):
                frac = (j / max(1, k - 1)) - 0.5
                ang = base_ang + frac * spread
                fine_xy[u, 0] = bx + r_arc * math.cos(ang)
                fine_xy[u, 1] = by + r_arc * math.sin(ang)

    pendant_groups: dict[tuple[int, int], list[int]] = defaultdict(list)
    for u, host_c, ei in level.pendant_attachments:
        pendant_groups[(ei, host_c)].append(u)

    for (ei, host_c), plist in pendant_groups.items():
        e = fine_edges[ei]
        core_in_e = [u for u in e.tolist() if u not in pendant_set]
        if core_in_e:
            nc_e = len(core_in_e)
            cx_e = sum(float(fine_xy[u, 0]) for u in core_in_e) / nc_e
            cy_e = sum(float(fine_xy[u, 1]) for u in core_in_e) / nc_e
            angs = sorted(math.atan2(float(fine_xy[u, 1]) - cy_e, float(fine_xy[u, 0]) - cx_e) for u in core_in_e)
            mean_r = sum(math.hypot(float(fine_xy[u, 0]) - cx_e, float(fine_xy[u, 1]) - cy_e) for u in core_in_e) / nc_e
            rad = max(0.42, min(1.25, mean_r + 0.22))
            if nc_e >= 2:
                best_gap = -1.0
                best_mid = 0.0
                for idx in range(nc_e):
                    a0 = angs[idx]
                    a1 = angs[(idx + 1) % nc_e]
                    gap = (a1 - a0) % (2.0 * math.pi)
                    if gap > best_gap:
                        best_gap = gap
                        best_mid = a0 + 0.5 * gap
                span_arc = min(best_gap * 0.72, 0.38 * len(plist))
            else:
                ox = float(fine_xy[core_in_e[0], 0]) - float(comp_center[0])
                oy = float(fine_xy[core_in_e[0], 1]) - float(comp_center[1])
                best_mid = math.atan2(oy, ox) + math.pi if math.hypot(ox, oy) > 1e-8 else 0.0
                span_arc = min(1.5, 0.38 * len(plist))
            np_l = len(plist)
            for j, u in enumerate(plist):
                frac = 0.0 if np_l == 1 else (j / float(np_l - 1)) - 0.5
                ang = best_mid + frac * span_arc
                fine_xy[u, 0] = cx_e + rad * math.cos(ang)
                fine_xy[u, 1] = cy_e + rad * math.sin(ang)
        else:
            bx = float(coarse_xy[host_c, 0])
            by = float(coarse_xy[host_c, 1])
            np_l = len(plist)
            rad = min(1.1, 0.42 + 0.09 * np_l)
            for j, u in enumerate(plist):
                ang = 2.0 * math.pi * (j / float(max(1, np_l)))
                fine_xy[u, 0] = bx + rad * math.cos(ang)
                fine_xy[u, 1] = by + rad * math.sin(ang)

    return fine_xy


def _radial_core_periphery_decongest(
    pos: np.ndarray,
    comp_faces: list[np.ndarray],
    *,
    cfg: MultilevelV2Config,
    max_passes: int = 3,
) -> np.ndarray:
    """Reduce overcrowded fill (> target_fill_hi) by keeping high-hub giant core compact
    while expanding peripheral / small-face vertices outward into an annular ring.
    """
    n = len(pos)
    if n < 12 or not comp_faces:
        return pos

    vdeg = np.zeros(n, dtype=float)
    v_giant = np.zeros(n, dtype=float)
    for f in comp_faces:
        k = len(f)
        for u in f.tolist():
            vdeg[u] += 1.0
            if k >= 20:
                v_giant[u] += 1.0

    core_score = vdeg + 1.8 * v_giant
    p90 = max(float(np.percentile(core_score, 90)), 1.0)
    core_thresh = max(float(np.percentile(core_score, 58)), 3.0)
    is_core = core_score >= core_thresh
    w_core = np.clip(core_score / p90, 0.0, 1.0)

    out = pos.copy()
    for _ in range(max_passes):
        ord_f = _fast_radial_order(comp_faces, out)
        lo = out.min(axis=0)
        hi = out.max(axis=0)
        bbox_a = max(float(hi[0] - lo[0]) * float(hi[1] - lo[1]), 1e-12)
        cur_fill = sum(abs(fast_signed_area(out[f])) for f in ord_f) / bbox_a
        if cur_fill <= cfg.target_fill_hi * 0.96:
            break

        center = np.mean(out[is_core], axis=0) if np.any(is_core) else np.mean(out, axis=0)
        rel = out - center
        ratio = math.sqrt(cur_fill / max(cfg.target_fill_init, 0.85))
        core_shrink = max(0.48, min(0.86, 1.0 / (ratio ** 0.65)))
        periph_expand = min(2.15, max(1.12, ratio ** 0.75))
        scale_v = core_shrink * w_core + periph_expand * (1.0 - w_core)
        out = center + rel * scale_v[:, None]
        out = _tame_outliers_softly(out, min(cfg.max_outlier_expansion, 2.45))

    return out


def _tame_outliers_softly(xy: np.ndarray, max_out_exp: float) -> np.ndarray:
    if len(xy) < 12:
        return xy
    q5 = np.percentile(xy, 5.0, axis=0)
    q95 = np.percentile(xy, 95.0, axis=0)
    core_span = float(max(q95[0] - q5[0], q95[1] - q5[1]))
    if core_span <= 1e-9:
        return xy
    lo = xy.min(axis=0)
    hi = xy.max(axis=0)
    full_span = float(max(hi[0] - lo[0], hi[1] - lo[1]))
    if full_span <= max_out_exp * core_span:
        return xy

    center = 0.5 * (q5 + q95)
    half_cap = 0.5 * max_out_exp * core_span
    half_core = 0.5 * np.maximum(q95 - q5, 0.25 * core_span)
    rel = xy - center
    out = xy.copy()
    for axis in (0, 1):
        lim_inner = float(half_core[axis]) * 1.15
        lim_outer = max(half_cap, lim_inner + 0.15 * core_span)
        a = np.abs(rel[:, axis])
        excess = a - lim_inner
        mask = excess > 0.0
        if np.any(mask):
            room = max(lim_outer - lim_inner, 1e-6)
            compressed = lim_inner + room * np.tanh(excess[mask] / room)
            out[mask, axis] = center[axis] + np.sign(rel[mask, axis]) * compressed
    return out


def _core_aware_pack_components(
    comps: list[list[int]],
    comp_coords: list[np.ndarray],
    *,
    cfg: MultilevelV2Config,
) -> np.ndarray:
    total_n = sum(len(c) for c in comps)
    xy = np.zeros((total_n, 2), dtype=float)
    if not comps:
        return xy

    c0 = _tame_outliers_softly(comp_coords[0], cfg.max_outlier_expansion)
    lo0, hi0 = c0.min(axis=0), c0.max(axis=0)
    shift0 = -0.5 * (lo0 + hi0)
    xy[comps[0]] = c0 + shift0
    if len(comps) == 1:
        return xy

    main_lo = lo0 + shift0
    main_hi = hi0 + shift0
    main_w = max(float(main_hi[0] - main_lo[0]), 1.0)
    main_h = max(float(main_hi[1] - main_lo[1]), 1.0)
    margin = max(0.45, min(1.2, cfg.pack_margin_ratio * 0.035 * max(main_w, main_h)))

    boxes = []
    for ci in range(1, len(comps)):
        cc = comp_coords[ci]
        lo, hi = cc.min(axis=0), cc.max(axis=0)
        w = max(float(hi[0] - lo[0]), 0.45)
        h = max(float(hi[1] - lo[1]), 0.45)
        boxes.append((ci, cc - lo, w, h))

    total_small_area = sum((w + margin) * (h + margin) for _, _, w, h in boxes)
    if main_w >= main_h:
        shelf_w = max(main_w, math.sqrt(total_small_area) * 1.2)
        cursor_x = main_lo[0]
        cursor_y = main_lo[1] - margin
        row_h = 0.0
        boxes.sort(key=lambda item: (-item[3], -item[2], item[0]))
        for ci, norm_cc, w, h in boxes:
            if cursor_x > main_lo[0] and (cursor_x - main_lo[0]) + w > shelf_w:
                cursor_x = main_lo[0]
                cursor_y -= row_h + margin
                row_h = 0.0
            origin = np.array([cursor_x, cursor_y - h], dtype=float)
            xy[comps[ci]] = norm_cc + origin
            cursor_x += w + margin
            row_h = max(row_h, h)
    else:
        shelf_h = max(main_h, math.sqrt(total_small_area) * 1.2)
        cursor_y = main_lo[1]
        cursor_x = main_hi[0] + margin
        col_w = 0.0
        boxes.sort(key=lambda item: (-item[2], -item[3], item[0]))
        for ci, norm_cc, w, h in boxes:
            if cursor_y > main_lo[1] and (cursor_y - main_lo[1]) + h > shelf_h:
                cursor_y = main_lo[1]
                cursor_x += col_w + margin
                col_w = 0.0
            origin = np.array([cursor_x, cursor_y], dtype=float)
            xy[comps[ci]] = norm_cc + origin
            cursor_y += h + margin
            col_w = max(col_w, w)

    lo, hi = xy.min(axis=0), xy.max(axis=0)
    xy -= 0.5 * (lo + hi)
    return xy


def _solve_component_multilevel_v2(
    comp_nodes: list[int],
    comp_edges: list[np.ndarray],
    *,
    cfg: MultilevelV2Config,
    seed: int,
    repulsion_weight: float,
) -> tuple[np.ndarray, list[tuple[int, int]]]:
    nc = len(comp_nodes)
    if nc == 0:
        return np.zeros((0, 2), dtype=float), []
    if nc == 1:
        return np.zeros((1, 2), dtype=float), [(1, len(comp_edges))]
    if nc == 2:
        return np.array([[-0.35, 0.0], [0.35, 0.0]], dtype=float), [(2, len(comp_edges))]

    if len(comp_edges) == 1 and len(comp_edges[0]) == nc:
        ang = np.linspace(0.0, 2.0 * math.pi, nc, endpoint=False)
        r = 0.65 * ((max(nc, 3) / 3.0) ** cfg.beta_radius)
        return np.stack([np.cos(ang), np.sin(ang)], axis=1) * r, [(nc, 1)]

    cur_n = nc
    cur_nw = np.ones(nc, dtype=float)
    cur_edges = [e.copy() for e in comp_edges if len(e) >= 2]
    cur_ew = np.ones(len(cur_edges), dtype=float)

    levels: list[_CoarseLevel] = []
    hierarchy_stats: list[tuple[int, int]] = [(cur_n, len(cur_edges))]

    if cur_n > max(6, cfg.coarsen_target_nodes // 2):
        twin_lvl = _contract_twins_and_pendants(cur_n, cur_nw, cur_edges, cur_ew)
        if twin_lvl is not None:
            levels.append(twin_lvl)
            cur_n = twin_lvl.n_nodes
            cur_nw = twin_lvl.node_weights
            cur_edges = twin_lvl.edges
            cur_ew = twin_lvl.edge_weights
            hierarchy_stats.append((cur_n, len(cur_edges)))

    while cur_n > cfg.coarsen_target_nodes and len(levels) < cfg.coarsen_max_levels:
        next_lvl = _heavy_edge_coarsen_step(cur_n, cur_nw, cur_edges, cur_ew)
        if next_lvl is None:
            break
        levels.append(next_lvl)
        cur_n = next_lvl.n_nodes
        cur_nw = next_lvl.node_weights
        cur_edges = next_lvl.edges
        cur_ew = next_lvl.edge_weights
        hierarchy_stats.append((cur_n, len(cur_edges)))

    pos = _spectral_embed_area_aware(cur_n, cur_nw, cur_edges, cur_ew, cfg=cfg, seed=seed)
    coarsest_iters = 52 if cur_n >= 12 else 30
    pos = _spatial_untangle_level_v2(
        pos,
        cur_edges,
        cur_nw,
        cfg=cfg,
        n_iters=coarsest_iters,
        repulsion_weight=repulsion_weight,
        seed=seed,
        is_finest=(len(levels) == 0),
    )

    for lvl_idx in range(len(levels) - 1, -1, -1):
        lvl = levels[lvl_idx]
        prev_n = len(pos)
        pos = _uncoarsen_step(pos, lvl, seed=seed)
        fine_nw = np.ones(lvl.fine_n, dtype=float) if lvl_idx == 0 else levels[lvl_idx - 1].node_weights
        fine_faces = [e for e in lvl.fine_edges if len(e) >= 3]
        if lvl.fine_n > prev_n:
            target_r_f = _sublinear_target_radii(
                fine_faces, fine_nw, beta=cfg.beta_radius, min_ratio=cfg.min_radius_ratio
            )
            desired_rms = _area_budget_rms(target_r_f, len(fine_faces), cfg.target_fill_init)
            mean_pos = pos.mean(axis=0)
            cur_rms = float(np.sqrt(np.mean(np.sum((pos - mean_pos) ** 2, axis=1))))
            if cur_rms > 1e-9 and desired_rms > cur_rms:
                expand = min(1.55, desired_rms / cur_rms)
                pos = mean_pos + (pos - mean_pos) * expand
        if lvl_idx == 0:
            n_ref_iters = 30 if lvl.fine_n <= 1200 else 22
        else:
            n_ref_iters = 11
        pos = _spatial_untangle_level_v2(
            pos,
            lvl.fine_edges,
            fine_nw,
            cfg=cfg,
            n_iters=n_ref_iters,
            repulsion_weight=repulsion_weight * (1.22 if lvl_idx == 0 else 1.0),
            seed=seed,
            is_finest=(lvl_idx == 0),
        )

    # Core-Periphery Decongestion + Fill-Controlled Stress Polish for dense / giant-face components
    comp_faces = [e for e in comp_edges if len(e) >= 3]
    if cfg.enable_fill_stress_polish and len(comp_faces) >= 8:
        lo_c = pos.min(axis=0)
        hi_c = pos.max(axis=0)
        bbox_a = max(float(hi_c[0] - lo_c[0]) * float(hi_c[1] - lo_c[1]), 1e-12)
        ord_tmp = _fast_radial_order(comp_faces, pos)
        fill_c = sum(abs(fast_signed_area(pos[f])) for f in ord_tmp) / bbox_a
        if fill_c > cfg.target_fill_hi:
            pos = _radial_core_periphery_decongest(pos, comp_faces, cfg=cfg)
            ord_tmp = _fast_radial_order(comp_faces, pos)
            face_sets_c = [set(f.tolist()) for f in comp_faces]
            lo_c = pos.min(axis=0)
            hi_c = pos.max(axis=0)
            span_c = max(float(hi_c[0] - lo_c[0]), float(hi_c[1] - lo_c[1]), 1.0)
            min_a_c = max(1e-18, min(1e-10, 1e-11 * span_c * span_c))
            ov_c = _fast_overlap_and_dsatur(pos, ord_tmp, list(range(len(ord_tmp))), face_sets_c, min_a_c)
            sm_cfg = StressMajorization25DConfig(
                max_iters=cfg.fill_polish_iters,
                beta_radius=cfg.beta_radius,
                min_radius_ratio=cfg.min_radius_ratio,
                target_fill_lo=cfg.target_fill_lo,
                target_fill_hi=cfg.target_fill_hi,
                w_spoke=2.5,
                w_ring=1.0,
                w_sep_same_layer=5.4,
                w_sep_near_layer=3.0,
                w_sep_far_layer=1.25,
                enclosure_boost=3.8,
                prefer_best_ov0_step=True,
                seed=seed,
            )
            sm_res = layer_aware_stress_majorization(pos, ord_tmp, ov_c["layers_local"], config=sm_cfg)
            if sm_res["diagnostics"]["invalid_faces_after"] == 0:
                pos = sm_res["coords"]
            # Gentle guardrail only if fill still exceeds 2.10
            lo_p = pos.min(axis=0)
            hi_p = pos.max(axis=0)
            ba_p = max(float(hi_p[0] - lo_p[0]) * float(hi_p[1] - lo_p[1]), 1e-12)
            ord_p = _fast_radial_order(comp_faces, pos)
            if sum(abs(fast_signed_area(pos[f])) for f in ord_p) / ba_p > 2.10:
                pos = _radial_core_periphery_decongest(pos, comp_faces, cfg=cfg, max_passes=2)
                ord_p2 = _fast_radial_order(comp_faces, pos)
                ov_p2 = _fast_overlap_and_dsatur(pos, ord_p2, list(range(len(ord_p2))), face_sets_c, min_a_c)
                sm_cfg2 = StressMajorization25DConfig(
                    max_iters=8,
                    beta_radius=cfg.beta_radius,
                    min_radius_ratio=cfg.min_radius_ratio,
                    target_fill_lo=cfg.target_fill_lo,
                    target_fill_hi=cfg.target_fill_hi,
                    w_spoke=2.6,
                    w_ring=1.0,
                    w_sep_same_layer=5.5,
                    w_sep_near_layer=3.2,
                    w_sep_far_layer=1.3,
                    enclosure_boost=3.8,
                    prefer_best_ov0_step=True,
                    seed=seed + 7,
                )
                sm_res2 = layer_aware_stress_majorization(pos, ord_p2, ov_p2["layers_local"], config=sm_cfg2)
                if sm_res2["diagnostics"]["invalid_faces_after"] == 0:
                    pos = sm_res2["coords"]

    return pos, hierarchy_stats


# ---------------------------------------------------------------------------
# Main Public Entry Point
# ---------------------------------------------------------------------------

def _build_output_records(
    nodes: list[dict],
    hyperedges: list[dict],
    xy: np.ndarray,
    members: list[np.ndarray],
    unique_edge_indices: list[list[int]],
    raw_edge_node_lists: list[list],
    *,
    preserve_order: bool,
) -> tuple[list[dict], list[dict]]:
    out_nodes = [{**n, "x": float(xy[i, 0]), "y": float(xy[i, 1])} for i, n in enumerate(nodes)]
    out_edges: list[dict] = []
    for ei, edge in enumerate(hyperedges):
        if preserve_order or len(unique_edge_indices[ei]) < 3:
            out_edges.append({**edge, "nodes": list(edge["nodes"])})
            continue
        ordered_ids = [nodes[int(u)]["id"] for u in members[ei]]
        if len(raw_edge_node_lists[ei]) == len(ordered_ids):
            new_nodes_list = ordered_ids
        else:
            counts = Counter(raw_edge_node_lists[ei])
            new_nodes_list = []
            for nid in ordered_ids:
                new_nodes_list.extend([nid] * counts[nid])
        out_edges.append({**edge, "nodes": new_nodes_list})
    return out_nodes, out_edges


def multilevel_init_v2(
    data: dict,
    seed: int = 0,
    config: MultilevelV2Config | Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    """Scale-fair, regime-adaptive multilevel XY initialization v2."""
    t0 = time.perf_counter()
    cfg = _merge_config(config)
    nodes, hyperedges, xy_in, unique_edge_indices, raw_edge_node_lists = _parse_payload(data)
    n_nodes = len(nodes)

    base_members = [np.asarray(u, dtype=int) for u in unique_edge_indices]
    face_indices = [ei for ei, m in enumerate(base_members) if len(m) >= 3]
    face_sets = [set(u) for u in unique_edge_indices]

    if n_nodes == 0:
        out_payload = copy.deepcopy(data)
        return {
            "nodes": [],
            "hyperedges": copy.deepcopy(hyperedges),
            "xy": np.zeros((0, 2), dtype=float),
            "members": [np.zeros(0, dtype=int) for _ in hyperedges],
            "payload": out_payload,
            "diagnostics": {
                "regime": "R1",
                "gate_action": "skip_keep_input",
                "fill": 0.0,
                "fill_before": 0.0,
                "ov0_before": 0,
                "ov0_after": 0,
                "dsatur_K_before": 0,
                "dsatur_K_after": 0,
                "omega_topo": 0,
                "med_area_norm_before": 0.0,
                "med_area_norm_after": 0.0,
                "outlier_expansion_ratio": 1.0,
                "invalid_faces_after_repair": 0,
                "init_s": round(time.perf_counter() - t0, 6),
            },
        }

    gate = diagnose_regime_and_gate(data, config=cfg)
    if gate["skip_from_scratch"]:
        out_nodes, out_edges = _build_output_records(
            nodes,
            hyperedges,
            xy_in,
            base_members,
            unique_edge_indices,
            raw_edge_node_lists,
            preserve_order=True,
        )
        out_payload = copy.deepcopy(data)
        out_payload["nodes"] = out_nodes
        out_payload["hyperedges"] = out_edges
        init_s = round(time.perf_counter() - t0, 6)
        return {
            "nodes": out_nodes,
            "hyperedges": out_edges,
            "xy": xy_in.copy(),
            "members": [m.copy() for m in base_members],
            "payload": out_payload,
            "diagnostics": {
                "regime": gate["regime"],
                "gate_action": "skip_keep_input",
                "fill": gate["fill_input"],
                "fill_before": gate["fill_input"],
                "ov0_before": gate["ov0"],
                "ov0_after": gate["ov0"],
                "dsatur_K_before": gate["dsatur_K"],
                "dsatur_K_after": gate["dsatur_K"],
                "omega_topo": gate["omega_topo"],
                "med_area_norm_before": gate["med_area_norm_input"],
                "med_area_norm_after": gate["med_area_norm_input"],
                "outlier_expansion_ratio": gate["outlier_expansion_input"],
                "invalid_faces_after_repair": gate["invalid_faces_input"],
                "gate_detail": gate,
                "init_s": init_s,
            },
        }

    comps = _connected_components(n_nodes, unique_edge_indices)
    node_to_comp = [0] * n_nodes
    node_to_local = [0] * n_nodes
    for ci, comp in enumerate(comps):
        for li, u in enumerate(comp):
            node_to_comp[u] = ci
            node_to_local[u] = li

    comp_edges: list[list[np.ndarray]] = [[] for _ in comps]
    for uniq in unique_edge_indices:
        if len(uniq) >= 2:
            ci = node_to_comp[uniq[0]]
            comp_edges[ci].append(np.asarray([node_to_local[u] for u in uniq], dtype=int))

    cand_configs = [
        (seed, cfg.repulsion_weight),
        (seed + 19, cfg.repulsion_weight * 1.45),
        (seed + 41, cfg.repulsion_weight * 0.85),
    ][: max(1, int(cfg.n_candidates))]

    best_cand: dict[str, Any] | None = None
    best_key: tuple | None = None

    for c_seed, rep_w in cand_configs:
        comp_coords: list[np.ndarray] = []
        main_hier: list[tuple[int, int]] = []
        for ci, comp in enumerate(comps):
            cc, hier = _solve_component_multilevel_v2(
                comp,
                comp_edges[ci],
                cfg=cfg,
                seed=c_seed,
                repulsion_weight=rep_w,
            )
            comp_coords.append(cc)
            if ci == 0:
                main_hier = hier

        xy = _core_aware_pack_components(comps, comp_coords, cfg=cfg)
        lo, hi = xy.min(axis=0), xy.max(axis=0)
        span = max(float(hi[0] - lo[0]), float(hi[1] - lo[1]), 1.0)
        d_min = cfg.min_dist_span_frac * span
        min_area = max(1e-18, min(1e-10, 1e-11 * span * span))

        if cfg.preserve_order:
            members = [m.copy() for m in base_members]
            xy = enforce_min_distance(xy, d_min)
            inv_cnt = sum(1 for fi in face_indices if not is_valid_simple_face(xy[members[fi]], min_area))
        else:
            xy, members, inv_cnt = repair_faces_non_crossing(
                xy,
                base_members,
                d_min=d_min,
                min_area=min_area,
                max_passes=cfg.max_repair_passes,
                verify_shapely=False,
            )

        geom = _compute_geometry_metrics(xy, members, face_indices)
        min_area_f = max(1e-18, min(1e-10, 1e-11 * geom["span"] * geom["span"]))
        ov_info = _fast_overlap_and_dsatur(xy, members, face_indices, face_sets, min_area_f)

        fill_penalty = 0 if geom["fill"] <= 2.5 else 1
        key = (inv_cnt, fill_penalty, ov_info["ov0"], ov_info["dsatur_K"], geom["outlier_expansion_ratio"])
        if best_key is None or key < best_key:
            best_key = key
            best_cand = {
                "xy": xy,
                "members": members,
                "invalid_faces": inv_cnt,
                "geom": geom,
                "ov_info": ov_info,
                "hierarchy_levels_main": main_hier,
            }

    assert best_cand is not None
    chosen_xy = best_cand["xy"]
    chosen_members = best_cand["members"]
    chosen_geom = best_cand["geom"]
    chosen_ov = best_cand["ov_info"]
    chosen_inv = best_cand["invalid_faces"]
    gate_action = "run_multilevel"

    if (
        cfg.allow_input_fallback
        and gate["invalid_faces_input"] == 0
        and gate["fill_input"] <= 2.5
        and chosen_ov["ov0"] > gate["ov0"]
        and chosen_ov["dsatur_K"] >= gate["dsatur_K"]
    ):
        chosen_xy = xy_in.copy()
        chosen_members = [m.copy() for m in base_members]
        chosen_geom = _compute_geometry_metrics(chosen_xy, chosen_members, face_indices)
        min_area_in = max(1e-18, min(1e-10, 1e-11 * chosen_geom["span"] * chosen_geom["span"]))
        chosen_ov = _fast_overlap_and_dsatur(chosen_xy, chosen_members, face_indices, face_sets, min_area_in)
        chosen_inv = chosen_ov["invalid_faces"]
        gate_action = "fallback_keep_input"

    out_nodes, out_edges = _build_output_records(
        nodes,
        hyperedges,
        chosen_xy,
        chosen_members,
        unique_edge_indices,
        raw_edge_node_lists,
        preserve_order=(cfg.preserve_order or gate_action == "fallback_keep_input"),
    )
    out_payload = copy.deepcopy(data)
    out_payload["nodes"] = out_nodes
    out_payload["hyperedges"] = out_edges

    init_s = round(time.perf_counter() - t0, 6)
    return {
        "nodes": out_nodes,
        "hyperedges": out_edges,
        "xy": chosen_xy,
        "members": chosen_members,
        "payload": out_payload,
        "diagnostics": {
            "regime": gate["regime"],
            "gate_action": gate_action,
            "fill": round(chosen_geom["fill"], 6),
            "fill_before": gate["fill_input"],
            "ov0_before": gate["ov0"],
            "ov0_after": chosen_ov["ov0"],
            "dsatur_K_before": gate["dsatur_K"],
            "dsatur_K_after": chosen_ov["dsatur_K"],
            "omega_topo": gate["omega_topo"],
            "med_area_norm_before": gate["med_area_norm_input"],
            "med_area_norm_after": round(chosen_geom["med_area_norm"], 8),
            "p10_area_norm_after": round(chosen_geom["p10_area_norm"], 8),
            "outlier_expansion_ratio": round(chosen_geom["outlier_expansion_ratio"], 4),
            "invalid_faces_after_repair": int(chosen_inv),
            "hierarchy_levels_main": best_cand["hierarchy_levels_main"],
            "gate_detail": gate,
            "init_s": init_s,
        },
    }
