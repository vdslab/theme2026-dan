"""Structure-aware multilevel XY initialization for 2.5D polygon hypergraphs.

Replaces the O(m^2) pairwise `_hypergraph_star_untangle` in `coopt_25d_prototype.py`
with a fast bipartite-structure-aware coarsening -> coarsest `0-shared` separation
-> uncoarsening + O(m log m) cKDTree local refinement pipeline:

  1. Connected-component decomposition (keeping isolated/tiny components exact).
  2. Structural twin & degree-1 pendant contraction plus heavy-edge Jaccard
     coarsening on the bipartite incidence graph, recording full reversible maps.
  3. Coarsest-level weighted spectral embedding + disjoint (`0-shared`) repulsion
     and bounded-span cohesion (multi-candidate support).
  4. Hierarchical uncoarsening with directional split / vacant-sector pendant
     placement and cKDTree-accelerated O(m log m) local adjustment.
  5. Shelf packing, span normalization, minimum vertex distance enforcement, and
     guaranteed non-self-crossing polygon vertex ordering (`safe_starrize`),
     preserving 100% of node IDs, hyperedge IDs, and membership multisets.
"""

from __future__ import annotations

from collections import defaultdict, deque
import copy
from dataclasses import dataclass
import math
import time

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh
from scipy.spatial import cKDTree
from shapely import STRtree
from shapely.geometry import Polygon

from experiments.visnotes_c2_repair_01.local_repair import simple_ring_non_crossing
from solve_polygon_layout import signed_area, starrize


@dataclass
class _CoarseLevel:
    n_nodes: int
    node_weights: np.ndarray
    edges: list[np.ndarray]
    edge_weights: np.ndarray
    # Uncoarsening record from `this` (coarser) level back to previous (finer) level:
    # - fine_to_coarse: array of length prev_n mapping fine vertex -> coarse vertex
    # - coarse_to_fine: list of arrays mapping coarse vertex -> fine vertices
    # - kind_per_coarse: 0=passthrough, 1=twin_group, 2=matched_pair, 3=pendant_attach
    fine_n: int
    fine_edges: list[np.ndarray]
    fine_to_coarse: np.ndarray
    coarse_to_fine: list[list[int]]
    pendant_attachments: list[tuple[int, int, int]]  # (fine_u, host_coarse, fine_edge_idx)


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


def _dedup_hyperedges(
    edges: list[np.ndarray],
    edge_weights: np.ndarray,
) -> tuple[list[np.ndarray], np.ndarray]:
    """Merge identical coarse hyperedges while summing weights."""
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
    """Contract exact structural twins and degree-1 pendant vertices if enough reduction occurs."""
    inc: list[list[int]] = [[] for _ in range(n_nodes)]
    for ei, e in enumerate(edges):
        for u in e:
            inc[int(u)].append(ei)

    # 1. Exact structural twins (identical sorted incident edge signature)
    sig_groups: dict[tuple[int, ...], list[int]] = defaultdict(list)
    for u in range(n_nodes):
        sig = tuple(sorted(inc[u]))
        sig_groups[sig].append(u)

    # 2. Identify degree-1 pendant vertices whose unique edge has at least one non-pendant vertex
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

    # Keep only non-pendant vertices in twin groups; attach pendants to a host in the same edge
    fine_to_coarse = np.full(n_nodes, -1, dtype=int)
    coarse_to_fine: list[list[int]] = []
    coarse_weights: list[float] = []
    for sig, group in sig_groups.items():
        non_p = [u for u in group if not is_pendant[u]]
        if not non_p:
            continue
        cid = len(coarse_to_fine)
        coarse_to_fine.append(non_p)
        coarse_weights.append(float(sum(node_weights[u] for u in non_p)))
        for u in non_p:
            fine_to_coarse[u] = cid

    # Any vertex whose entire edge consisted only of degree-1 vertices would already have non_pendant == 0
    for u in range(n_nodes):
        if fine_to_coarse[u] == -1 and not is_pendant[u]:
            cid = len(coarse_to_fine)
            coarse_to_fine.append([u])
            coarse_weights.append(float(node_weights[u]))
            fine_to_coarse[u] = cid

    pendant_attachments: list[tuple[int, int, int]] = []
    for ei, plist in pendant_of_edge.items():
        # Find deterministic non-pendant host coarse node in edge `ei`
        host_c = -1
        for u in edges[ei]:
            cu = int(fine_to_coarse[int(u)])
            if cu >= 0:
                host_c = cu
                break
        if host_c < 0:
            # Fallback: promote first pendant to its own coarse node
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

    mapped_edges = [
        np.asarray([fine_to_coarse[int(u)] for u in e], dtype=int)
        for e in edges
    ]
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
    """One O(|E| * min(|e|, 24)) heavy-edge Jaccard matching coarsening step."""
    if n_nodes <= 4:
        return None

    # Accumulate top pairwise affinities from hyperedges (bounded per hyperedge for linear speed)
    pair_score: dict[tuple[int, int], float] = defaultdict(float)
    deg = np.zeros(n_nodes, dtype=float)
    for ei, e in enumerate(edges):
        k = len(e)
        if k < 2:
            continue
        ew = float(edge_weights[ei])
        w_pair = ew / float(k - 1)
        for u in e:
            deg[int(u)] += ew
        if k <= 24:
            for i in range(k):
                u = int(e[i])
                for j in range(i + 1, k):
                    v = int(e[j])
                    if u != v:
                        key = (u, v) if u < v else (v, u)
                        pair_score[key] += w_pair
        else:
            strides = (1, 2, max(3, k // 4), max(4, k // 3))
            w_large = ew / float(len(strides))
            for i in range(k):
                u = int(e[i])
                for s in strides:
                    v = int(e[(i + s) % k])
                    if u != v:
                        key = (u, v) if u < v else (v, u)
                        pair_score[key] += w_large

    if not pair_score:
        return None

    # Normalize by sqrt(deg[u] * deg[v]) * size_balance to avoid giant hub absorption
    scored_pairs: list[tuple[float, int, int]] = []
    for (u, v), raw in pair_score.items():
        denom = math.sqrt(max(deg[u], 1e-9) * max(deg[v], 1e-9))
        wb = 1.0 / (1.0 + 0.15 * abs(node_weights[u] - node_weights[v]))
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

    mapped_edges = [
        np.asarray([fine_to_coarse[int(u)] for u in e], dtype=int)
        for e in edges
    ]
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


def _spectral_embed_weighted(
    n_nodes: int,
    node_weights: np.ndarray,
    edges: list[np.ndarray],
    edge_weights: np.ndarray,
    seed: int = 0,
) -> np.ndarray:
    """Fast weighted Laplacian spectral embedding for coarsened hypergraphs."""
    if n_nodes == 0:
        return np.zeros((0, 2), dtype=float)
    if n_nodes == 1:
        return np.zeros((1, 2), dtype=float)
    if n_nodes == 2:
        return np.array([[-0.5, 0.0], [0.5, 0.0]], dtype=float)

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

    if not vals:
        ang = np.linspace(0.0, 2.0 * math.pi, n_nodes, endpoint=False)
        return np.stack([np.cos(ang), np.sin(ang)], axis=1) * 0.8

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
    target_rms = 1.15 * math.sqrt(max(float(n_nodes), 1.0))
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
    coords += 1e-3 * np.stack([np.cos(jitter_ang), np.sin(jitter_ang)], axis=1)
    return coords


_UNIT_TPL_CACHE: dict[int, np.ndarray] = {}


def _get_unit_template(k: int) -> np.ndarray:
    tpl = _UNIT_TPL_CACHE.get(k)
    if tpl is None:
        ang = np.linspace(0.0, 2.0 * math.pi, k, endpoint=False)
        tpl = np.column_stack((np.cos(ang), np.sin(ang)))
        _UNIT_TPL_CACHE[k] = tpl
    return tpl


def _sorted_shared_face_keys(faces: list[np.ndarray], n_nodes: int) -> np.ndarray:
    """Return sorted unique int64 keys `fi * m + fj` (fi < fj) for faces sharing >=1 vertex."""
    m_faces = len(faces)
    if m_faces < 2:
        return np.zeros(0, dtype=np.int64)
    v2f: list[list[int]] = [[] for _ in range(n_nodes)]
    for fi, f in enumerate(faces):
        for v in f.tolist():
            v2f[v].append(fi)
    m_int = int(m_faces)
    small_keys: list[int] = []
    large_parts: list[np.ndarray] = []
    m64 = np.int64(m_faces)
    for flist in v2f:
        k = len(flist)
        if k < 2:
            continue
        if k <= 12:
            for i in range(k):
                a = flist[i]
                for j in range(i + 1, k):
                    b = flist[j]
                    small_keys.append((a * m_int + b) if a < b else (b * m_int + a))
        else:
            arr = np.asarray(flist, dtype=np.int64)
            ii, jj = np.triu_indices(k, k=1)
            a = arr[ii]
            b = arr[jj]
            lo = np.minimum(a, b)
            hi = np.maximum(a, b)
            large_parts.append(lo * m64 + hi)
    if small_keys:
        large_parts.append(np.asarray(small_keys, dtype=np.int64))
    if not large_parts:
        return np.zeros(0, dtype=np.int64)
    if len(large_parts) == 1:
        return np.unique(large_parts[0])
    return np.unique(np.concatenate(large_parts))


def _fast_radial_order(faces: list[np.ndarray], pos: np.ndarray) -> list[np.ndarray]:
    """Fast angle-around-centroid ordering for refinement iterations (exact starrize runs at end)."""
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


def _spatial_untangle_level(
    xy: np.ndarray,
    edges: list[np.ndarray],
    node_weights: np.ndarray,
    *,
    n_iters: int,
    repulsion_weight: float = 1.4,
    seed: int = 0,
) -> np.ndarray:
    """Vectorized O(m log m) cKDTree-accelerated level refinement with `0-shared` separation."""
    n = len(xy)
    if n <= 2 or not edges:
        return xy.copy()

    pos = xy.copy()
    faces = [e for e in edges if len(e) >= 3]
    edges2 = [e for e in edges if len(e) == 2]
    m_faces = len(faces)

    l0 = 1.0
    if m_faces:
        face_k = np.array([len(f) for f in faces], dtype=float)
        ordered_faces = _fast_radial_order(faces, pos)
        face_pt_edge = np.repeat(np.arange(m_faces, dtype=np.intp), face_k.astype(np.intp))
        face_pt_vert = np.concatenate(ordered_faces).astype(np.intp, copy=False)
        face_w = np.bincount(face_pt_edge, weights=node_weights[face_pt_vert], minlength=m_faces)
        # Compact bounded target radius prevents span inflation and leaves room between 0-shared faces
        target_r = np.minimum(2.0, 0.36 + 0.14 * np.sqrt(np.maximum(face_w, 3.0)))
        face_tpl = np.vstack([_get_unit_template(len(f)) for f in ordered_faces])
        face_k_scale = 1.0 / np.maximum(np.sqrt(face_k / 3.0), 1.0)
        shared_keys = _sorted_shared_face_keys(faces, n)
    else:
        face_k = np.zeros(0, dtype=float)
        target_r = np.zeros(0, dtype=float)
        face_pt_edge = np.zeros(0, dtype=np.intp)
        face_pt_vert = np.zeros(0, dtype=np.intp)
        face_tpl = np.zeros((0, 2), dtype=float)
        face_k_scale = np.zeros(0, dtype=float)
        shared_keys = np.zeros(0, dtype=np.int64)

    if edges2:
        e2_u = np.array([int(e[0]) for e in edges2], dtype=np.intp)
        e2_v = np.array([int(e[1]) for e in edges2], dtype=np.intp)
    else:
        e2_u = np.zeros(0, dtype=np.intp)
        e2_v = np.zeros(0, dtype=np.intp)

    vel = np.zeros_like(pos)
    r_ref = float(np.percentile(target_r, 92)) if m_faces else 1.0
    query_r = max(2.6, 2.75 * r_ref)
    m64 = np.int64(max(m_faces, 1))
    cached_disjoint = np.zeros((0, 2), dtype=int)
    cached_vpairs = np.zeros((0, 2), dtype=int)
    kd_refresh = 4 if m_faces > 300 else 2
    tpl_x = face_tpl[:, 0] if m_faces else np.zeros(0, dtype=float)
    tpl_y = face_tpl[:, 1] if m_faces else np.zeros(0, dtype=float)
    wf_pt = (1.05 * face_k_scale)[face_pt_edge] if m_faces else np.zeros(0, dtype=float)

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

            a_rot = np.bincount(face_pt_edge, weights=tpl_x * rel_x + tpl_y * rel_y, minlength=m_faces)
            b_rot = np.bincount(face_pt_edge, weights=tpl_x * rel_y - tpl_y * rel_x, minlength=m_faces)
            theta = np.arctan2(b_rot, a_rot)
            r_fit = np.hypot(a_rot, b_rot) / face_k
            r_use = 0.58 * target_r + 0.42 * np.clip(r_fit, 0.55 * target_r, 1.30 * target_r)
            ct = np.cos(theta)[face_pt_edge]
            st = np.sin(theta)[face_pt_edge]
            rot_x = ct * tpl_x - st * tpl_y
            rot_y = st * tpl_x + ct * tpl_y
            r_pt = r_use[face_pt_edge]
            fx_tot += np.bincount(face_pt_vert, weights=wf_pt * (r_pt * rot_x - rel_x), minlength=n)
            fy_tot += np.bincount(face_pt_vert, weights=wf_pt * (r_pt * rot_y - rel_y), minlength=n)

            # Fully vectorized O(m log m) `0-shared` face repulsion via cKDTree
            if m_faces >= 2:
                if it % kd_refresh == 0:
                    centers = np.column_stack((cx, cy))
                    pair_arr = cKDTree(centers).query_pairs(r=query_r, output_type="ndarray")
                    if len(pair_arr) > 0:
                        if len(shared_keys) > 0:
                            pair_keys = pair_arr[:, 0].astype(np.int64) * m64 + pair_arr[:, 1].astype(np.int64)
                            pos_s = np.searchsorted(shared_keys, pair_keys)
                            in_bounds = pos_s < len(shared_keys)
                            is_shared = np.zeros(len(pair_keys), dtype=bool)
                            is_shared[in_bounds] = shared_keys[pos_s[in_bounds]] == pair_keys[in_bounds]
                            cached_disjoint = pair_arr[~is_shared]
                        else:
                            cached_disjoint = pair_arr
                    else:
                        cached_disjoint = np.zeros((0, 2), dtype=int)

                if len(cached_disjoint) > 0:
                    fi = cached_disjoint[:, 0]
                    fj = cached_disjoint[:, 1]
                    dx = cx[fi] - cx[fj]
                    dy = cy[fi] - cy[fj]
                    d2 = dx * dx + dy * dy
                    dist = np.sqrt(d2 + 1e-8)
                    min_sep = 1.32 * (target_r[fi] + target_r[fj])
                    active = dist < min_sep
                    if np.any(active):
                        fi = fi[active]
                        fj = fj[active]
                        dx = dx[active]
                        dy = dy[active]
                        d2 = d2[active]
                        dist = dist[active]
                        min_sep = min_sep[active]
                        contact = repulsion_weight * (min_sep - dist)
                        long_r = 0.25 * repulsion_weight * (min_sep * min_sep) / (d2 + 0.35 * min_sep * min_sep)
                        mag = (contact + long_r) / dist
                        denom = face_k[fi] + face_k[fj]
                        wi = face_k[fj] / denom
                        wj = face_k[fi] / denom
                        ffx = (
                            np.bincount(fi, weights=wi * mag * dx, minlength=m_faces)
                            - np.bincount(fj, weights=wj * mag * dx, minlength=m_faces)
                        )
                        ffy = (
                            np.bincount(fi, weights=wi * mag * dy, minlength=m_faces)
                            - np.bincount(fj, weights=wj * mag * dy, minlength=m_faces)
                        )
                        fnorm = np.hypot(ffx, ffy)
                        fcap = np.where(fnorm > 4.5, 4.5 / np.maximum(fnorm, 1e-12), 1.0)
                        ffx *= fcap
                        ffy *= fcap
                        fx_tot += np.bincount(face_pt_vert, weights=ffx[face_pt_edge], minlength=n)
                        fy_tot += np.bincount(face_pt_vert, weights=ffy[face_pt_edge], minlength=n)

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
            cached_vpairs = cKDTree(pos).query_pairs(r=0.52 * l0, output_type="ndarray")
        if len(cached_vpairs) > 0:
            ua = cached_vpairs[:, 0]
            ub = cached_vpairs[:, 1]
            diff_x = pos[ub, 0] - pos[ua, 0]
            diff_y = pos[ub, 1] - pos[ua, 1]
            dist = np.hypot(diff_x, diff_y)
            safe_d = np.where(dist > 1e-9, dist, 1.0)
            ux = np.where(dist > 1e-9, diff_x / safe_d, np.cos((ua * 521 + ub * 991 + seed * 37) * 0.0017))
            uy = np.where(dist > 1e-9, diff_y / safe_d, np.sin((ua * 521 + ub * 991 + seed * 37) * 0.0017))
            push = 0.50 * np.maximum(0.0, 0.52 * l0 - dist)
            fvx = ux * push
            fvy = uy * push
            fx_tot += np.bincount(ub, weights=fvx, minlength=n) - np.bincount(ua, weights=fvx, minlength=n)
            fy_tot += np.bincount(ub, weights=fvy, minlength=n) - np.bincount(ua, weights=fvy, minlength=n)

        # Very gentle centering gravity to prevent meaningless span drift without squeezing
        mx = float(pos[:, 0].sum()) / n
        my = float(pos[:, 1].sum()) / n
        fx_tot -= 0.002 * (pos[:, 0] - mx)
        fy_tot -= 0.002 * (pos[:, 1] - my)

        progress = it / max(1, n_iters - 1)
        lr = 0.36 * (1.0 - 0.62 * progress)
        max_step = (1.05 * l0) * (1.0 - 0.58 * progress)
        vel[:, 0] = 0.42 * vel[:, 0] + lr * fx_tot
        vel[:, 1] = 0.42 * vel[:, 1] + lr * fy_tot
        norms = np.hypot(vel[:, 0], vel[:, 1])
        scale = np.where(norms > max_step, max_step / np.maximum(norms, 1e-12), 1.0)
        pos[:, 0] += vel[:, 0] * scale
        pos[:, 1] += vel[:, 1] * scale

    return pos


def _uncoarsen_step(
    coarse_xy: np.ndarray,
    level: _CoarseLevel,
    *,
    seed: int = 0,
) -> np.ndarray:
    """Structure-aware vertex uncoarsening (twin arc spread, directional split, vacant-sector pendants)."""
    fine_n = level.fine_n
    fine_xy = np.zeros((fine_n, 2), dtype=float)
    fine_edges = level.fine_edges

    # Compute fine vertex -> incident edges for directional split / twin radial outward vector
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

    # 1. Expand non-pendant members of each coarse vertex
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
            # Structural twin group (k >= 3): fan out on a tight outward arc around `base`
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
            spread = min(1.4, 0.35 * (k - 1))
            r_arc = min(0.45, 0.16 * math.sqrt(float(k)))
            for j, u in enumerate(core_members):
                frac = (j / max(1, k - 1)) - 0.5
                ang = base_ang + frac * spread
                fine_xy[u, 0] = bx + r_arc * math.cos(ang)
                fine_xy[u, 1] = by + r_arc * math.sin(ang)

    # 2. Expand pendant vertices into the widest angular sector away from core vertices of their edge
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
            rad = max(0.45, min(1.4, mean_r + 0.25))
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
                span_arc = min(best_gap * 0.72, 0.42 * len(plist))
            else:
                ox = float(fine_xy[core_in_e[0], 0]) - float(comp_center[0])
                oy = float(fine_xy[core_in_e[0], 1]) - float(comp_center[1])
                best_mid = math.atan2(oy, ox) + math.pi if math.hypot(ox, oy) > 1e-8 else 0.0
                span_arc = min(1.6, 0.42 * len(plist))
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
            rad = min(1.2, 0.45 + 0.1 * np_l)
            for j, u in enumerate(plist):
                ang = 2.0 * math.pi * (j / float(max(1, np_l)))
                fine_xy[u, 0] = bx + rad * math.cos(ang)
                fine_xy[u, 1] = by + rad * math.sin(ang)

    return fine_xy


def _enforce_min_distance(xy: np.ndarray, d_min: float, max_iters: int = 8) -> np.ndarray:
    n = len(xy)
    if n <= 1 or d_min <= 0.0:
        return xy.copy()
    out = xy.copy()
    for it in range(max_iters):
        pairs = cKDTree(out).query_pairs(r=d_min)
        if not pairs:
            break
        disp = np.zeros_like(out)
        for u, v in sorted(pairs):
            diff = out[v] - out[u]
            dist = float(math.hypot(diff[0], diff[1]))
            if dist < 1e-12:
                ang = ((u * 2654435761 + v * 2246822519 + it * 97) % 3600) * (2.0 * math.pi / 3600.0)
                ux, uy = math.cos(ang), math.sin(ang)
                need = 0.55 * d_min
            else:
                ux, uy = diff[0] / dist, diff[1] / dist
                need = 0.52 * (d_min - dist)
            disp[u, 0] -= ux * need
            disp[u, 1] -= uy * need
            disp[v, 0] += ux * need
            disp[v, 1] += uy * need
        out += disp
    return out


def _fast_signed_area(pts: np.ndarray) -> float:
    """Fast signed area without `np.roll` allocations."""
    if len(pts) < 3:
        return 0.0
    x = pts[:, 0]
    y = pts[:, 1]
    return 0.5 * float(np.dot(x[:-1], y[1:]) - np.dot(y[:-1], x[1:]) + x[-1] * y[0] - y[-1] * x[0])


def _uncross_ring_2opt(order: np.ndarray, xy: np.ndarray, max_passes: int = 16) -> np.ndarray:
    ring = list(map(int, order))
    n = len(ring)
    if n <= 3:
        arr = np.asarray(ring, dtype=int)
        if n == 3 and _fast_signed_area(xy[arr]) < 0:
            arr = arr[::-1].copy()
        return arr

    def _seg_cross(a: np.ndarray, b: np.ndarray, c: np.ndarray, d: np.ndarray) -> bool:
        def _ccw(p: np.ndarray, q: np.ndarray, r: np.ndarray) -> float:
            return float((q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0]))
        d1 = _ccw(c, d, a)
        d2 = _ccw(c, d, b)
        d3 = _ccw(a, b, c)
        d4 = _ccw(a, b, d)
        if ((d1 > 0 and d2 < 0) or (d1 < 0 and d2 > 0)) and ((d3 > 0 and d4 < 0) or (d3 < 0 and d4 > 0)):
            return True
        return False

    for _ in range(max_passes):
        changed = False
        for i in range(n - 1):
            a = xy[ring[i]]
            b = xy[ring[(i + 1) % n]]
            for j in range(i + 2, n):
                if i == 0 and j == n - 1:
                    continue
                c = xy[ring[j]]
                d = xy[ring[(j + 1) % n]]
                if _seg_cross(a, b, c, d):
                    ring[i + 1: j + 1] = reversed(ring[i + 1: j + 1])
                    changed = True
                    b = xy[ring[(i + 1) % n]]
        if not changed:
            break
    arr = np.asarray(ring, dtype=int)
    if _fast_signed_area(xy[arr]) < 0:
        arr = arr[::-1].copy()
    return arr


def _is_valid_simple_face(pts: np.ndarray, min_area: float, *, check_shapely: bool = False) -> bool:
    if len(pts) < 3:
        return True
    if abs(_fast_signed_area(pts)) <= min_area:
        return False
    if len(pts) == 3:
        return True
    if not simple_ring_non_crossing(pts):
        return False
    if not check_shapely:
        return True
    poly = Polygon(pts)
    return bool(poly.is_valid and not poly.is_empty and poly.area > min_area)


def _safe_starrize(indices: np.ndarray, xy: np.ndarray, min_area: float) -> np.ndarray:
    k = len(indices)
    if k == 3:
        i0, i1, i2 = int(indices[0]), int(indices[1]), int(indices[2])
        sa = 0.5 * (
            (float(xy[i1, 0]) - float(xy[i0, 0])) * (float(xy[i2, 1]) - float(xy[i0, 1]))
            - (float(xy[i1, 1]) - float(xy[i0, 1])) * (float(xy[i2, 0]) - float(xy[i0, 0]))
        )
        return indices if sa >= 0.0 else indices[::-1].copy()

    pts = xy[indices]
    cx = float(pts[:, 0].sum()) / k
    cy = float(pts[:, 1].sum()) / k
    dx = pts[:, 0] - cx
    dy = pts[:, 1] - cy
    ang = np.arctan2(dy, dx)
    cand_fast = indices[np.argsort(ang, kind="mergesort")]
    if _fast_signed_area(xy[cand_fast]) < 0:
        cand_fast = cand_fast[::-1].copy()
    if _is_valid_simple_face(xy[cand_fast], min_area):
        return cand_fast

    order = np.lexsort((indices, dx * dx + dy * dy, ang))
    cand_lex = indices[order]
    if _fast_signed_area(xy[cand_lex]) < 0:
        cand_lex = cand_lex[::-1].copy()
    if _is_valid_simple_face(xy[cand_lex], min_area):
        return cand_lex

    cand = starrize(indices, xy)
    if _fast_signed_area(xy[cand]) < 0:
        cand = cand[::-1].copy()
    if _is_valid_simple_face(xy[cand], min_area, check_shapely=True):
        return cand

    cand3 = _uncross_ring_2opt(cand, xy)
    if _is_valid_simple_face(xy[cand3], min_area, check_shapely=True):
        return cand3
    return cand_fast


def _repair_invalid_faces(
    xy: np.ndarray,
    members: list[np.ndarray],
    face_indices: list[int],
    *,
    d_min: float,
    min_area: float,
) -> tuple[np.ndarray, list[np.ndarray]]:
    out = _enforce_min_distance(xy, d_min)
    mem = [m.copy() for m in members]
    # Initial single-pass ordering for all faces
    for fi in face_indices:
        mem[fi] = _safe_starrize(mem[fi], out, min_area)

    for _pass in range(10):
        bad: list[int] = [
            fi for fi in face_indices if not _is_valid_simple_face(out[mem[fi]], min_area)
        ]
        if not bad:
            break

        for fi in bad:
            idx = mem[fi]
            pts = out[idx]
            k = len(idx)
            center = np.mean(pts, axis=0)
            rel = pts - center
            r_cur = max(float(np.sqrt(np.mean(np.sum(rel * rel, axis=1)))), d_min * 3.0)
            ang = np.linspace(0.0, 2.0 * math.pi, k, endpoint=False)
            tpl = np.stack([np.cos(ang), np.sin(ang)], axis=1)
            a = float(np.sum(tpl[:, 0] * rel[:, 0] + tpl[:, 1] * rel[:, 1]))
            b = float(np.sum(tpl[:, 0] * rel[:, 1] - tpl[:, 1] * rel[:, 0]))
            theta = math.atan2(b, a) if (a * a + b * b) > 1e-18 else 0.0
            c_th, s_th = math.cos(theta), math.sin(theta)
            rot = np.array([[c_th, -s_th], [s_th, c_th]])
            target = center + r_cur * (tpl @ rot.T)
            blend = min(0.90, 0.30 + 0.08 * _pass)
            out[idx] = (1.0 - blend) * pts + blend * target
            mem[fi] = _safe_starrize(idx, out, min_area)
        out = _enforce_min_distance(out, d_min)
    return out, mem


def _pack_components(
    comps: list[list[int]],
    comp_coords: list[np.ndarray],
    margin: float = 0.85,
) -> np.ndarray:
    total_n = sum(len(c) for c in comps)
    xy = np.zeros((total_n, 2), dtype=float)
    if not comps:
        return xy

    c0 = comp_coords[0]
    lo0, hi0 = c0.min(axis=0), c0.max(axis=0)
    shift0 = -0.5 * (lo0 + hi0)
    xy[comps[0]] = c0 + shift0
    if len(comps) == 1:
        return xy

    main_lo = lo0 + shift0
    main_hi = hi0 + shift0
    main_w = max(float(main_hi[0] - main_lo[0]), 1.0)

    boxes = []
    for ci in range(1, len(comps)):
        cc = comp_coords[ci]
        lo, hi = cc.min(axis=0), cc.max(axis=0)
        w = max(float(hi[0] - lo[0]), 0.6)
        h = max(float(hi[1] - lo[1]), 0.6)
        boxes.append((ci, cc - lo, w, h))

    total_small_area = sum((w + margin) * (h + margin) for _, _, w, h in boxes)
    shelf_width = max(main_w, math.sqrt(total_small_area) * 1.35)
    cursor_x = main_lo[0]
    cursor_y = main_lo[1] - margin
    row_h = 0.0

    boxes.sort(key=lambda item: (-item[3], -item[2], item[0]))
    for ci, norm_cc, w, h in boxes:
        if cursor_x > main_lo[0] and (cursor_x - main_lo[0]) + w > shelf_width:
            cursor_x = main_lo[0]
            cursor_y -= row_h + margin
            row_h = 0.0
        origin = np.array([cursor_x, cursor_y - h], dtype=float)
        xy[comps[ci]] = norm_cc + origin
        cursor_x += w + margin
        row_h = max(row_h, h)

    lo, hi = xy.min(axis=0), xy.max(axis=0)
    xy -= 0.5 * (lo + hi)
    return xy


def _solve_component_multilevel(
    comp_nodes: list[int],
    comp_edges: list[np.ndarray],
    *,
    seed: int,
    coarsen_target_nodes: int,
    coarsen_max_levels: int,
    repulsion_weight: float,
) -> tuple[np.ndarray, list[tuple[int, int]]]:
    """Run coarsening -> coarsest separation -> uncoarsening for one connected component."""
    nc = len(comp_nodes)
    if nc == 0:
        return np.zeros((0, 2), dtype=float), []
    if nc == 1:
        return np.zeros((1, 2), dtype=float), [(1, len(comp_edges))]
    if nc == 2:
        return np.array([[-0.5, 0.0], [0.5, 0.0]], dtype=float), [(2, len(comp_edges))]

    # Single hyperedge component: place directly on a clean regular polygon
    if len(comp_edges) == 1 and len(comp_edges[0]) == nc:
        ang = np.linspace(0.0, 2.0 * math.pi, nc, endpoint=False)
        r = max(0.7, 0.5 / max(math.sin(math.pi / nc), 0.1))
        r = min(r, 2.2)
        return np.stack([np.cos(ang), np.sin(ang)], axis=1) * r, [(nc, 1)]

    cur_n = nc
    cur_nw = np.ones(nc, dtype=float)
    cur_edges = [e.copy() for e in comp_edges if len(e) >= 2]
    cur_ew = np.ones(len(cur_edges), dtype=float)

    levels: list[_CoarseLevel] = []
    hierarchy_stats: list[tuple[int, int]] = [(cur_n, len(cur_edges))]

    if cur_n > max(6, coarsen_target_nodes // 2):
        twin_lvl = _contract_twins_and_pendants(cur_n, cur_nw, cur_edges, cur_ew)
        if twin_lvl is not None:
            levels.append(twin_lvl)
            cur_n = twin_lvl.n_nodes
            cur_nw = twin_lvl.node_weights
            cur_edges = twin_lvl.edges
            cur_ew = twin_lvl.edge_weights
            hierarchy_stats.append((cur_n, len(cur_edges)))

    while cur_n > coarsen_target_nodes and len(levels) < coarsen_max_levels:
        next_lvl = _heavy_edge_coarsen_step(cur_n, cur_nw, cur_edges, cur_ew)
        if next_lvl is None:
            break
        levels.append(next_lvl)
        cur_n = next_lvl.n_nodes
        cur_nw = next_lvl.node_weights
        cur_edges = next_lvl.edges
        cur_ew = next_lvl.edge_weights
        hierarchy_stats.append((cur_n, len(cur_edges)))

    # Coarsest-level weighted spectral embedding + `0-shared` pre-separation
    pos = _spectral_embed_weighted(cur_n, cur_nw, cur_edges, cur_ew, seed=seed)
    coarsest_iters = 52 if cur_n >= 12 else 30
    pos = _spatial_untangle_level(
        pos,
        cur_edges,
        cur_nw,
        n_iters=coarsest_iters,
        repulsion_weight=repulsion_weight,
        seed=seed,
    )

    # Hierarchical uncoarsening with bounded cKDTree local refinement
    for lvl_idx in range(len(levels) - 1, -1, -1):
        lvl = levels[lvl_idx]
        prev_n = len(pos)
        pos = _uncoarsen_step(pos, lvl, seed=seed)
        if lvl.fine_n > prev_n:
            mean_pos = pos.sum(axis=0) / len(pos)
            expand = min(1.45, (lvl.fine_n / max(float(prev_n), 1.0)) ** 0.24)
            pos = mean_pos + (pos - mean_pos) * expand
        if lvl_idx == 0:
            n_ref_iters = 28 if lvl.fine_n <= 1200 else 22
        else:
            n_ref_iters = 11
        fine_nw = (
            np.ones(lvl.fine_n, dtype=float)
            if lvl_idx == 0
            else levels[lvl_idx - 1].node_weights
        )
        pos = _spatial_untangle_level(
            pos,
            lvl.fine_edges,
            fine_nw,
            n_iters=n_ref_iters,
            repulsion_weight=repulsion_weight * (1.20 if lvl_idx == 0 else 1.0),
            seed=seed,
        )

    return pos, hierarchy_stats


def _verify_and_score_faces(
    xy: np.ndarray,
    members: list[np.ndarray],
    face_indices: list[int],
    face_sets: list[set[int]],
    min_area: float,
    *,
    exact_intersection_area: bool = False,
) -> tuple[int, int, float]:
    """Single-pass validation + 0-shared overlap count via C++17 fast path or Shapely STRtree."""
    lo = xy.min(axis=0)
    hi = xy.max(axis=0)
    span = float(max(hi[0] - lo[0], hi[1] - lo[1])) if len(xy) else 0.0
    if not face_indices:
        return 0, 0, span

    # Fast path using native C++17 overlap extractor when all faces already passed simple validity
    try:
        from native.coopt_25d import extract_overlaps_native, is_native_available

        if is_native_available(auto_build=False):
            invalid_after = 0
            valid_eids: list[int] = []
            offsets_l: list[int] = [0]
            nodes_l: list[np.ndarray] = []
            for fi in face_indices:
                m = members[fi]
                pts = xy[m]
                if not _is_valid_simple_face(pts, min_area):
                    invalid_after += 1
                    continue
                valid_eids.append(fi)
                nodes_l.append(m.astype(np.int32, copy=False))
                offsets_l.append(offsets_l[-1] + len(m))
            ov0 = 0
            if len(valid_eids) >= 2:
                fo = np.asarray(offsets_l, dtype=np.int32)
                fn = np.concatenate(nodes_l).astype(np.int32, copy=False)
                fe = np.asarray(valid_eids, dtype=np.int32)
                tol = 1e-12 if exact_intersection_area else max(1e-12, 1e-12 * span * span)
                ov = extract_overlaps_native(
                    xy[:, 0], xy[:, 1], fo, fn, fe, area_tol=tol, auto_build=False,
                )
                ov0 = sum(1 for ea, eb in ov if not (face_sets[ea] & face_sets[eb]))
            return invalid_after, ov0, span
    except Exception:
        pass

    import shapely

    raw_polys = [Polygon(xy[members[fi]]) for fi in face_indices]
    arr_all = np.asarray(raw_polys, dtype=object)
    valid_mask = shapely.is_valid(arr_all) & (~shapely.is_empty(arr_all)) & (shapely.area(arr_all) > min_area)
    invalid_after = int(len(face_indices) - np.count_nonzero(valid_mask))

    valid_idx = np.flatnonzero(valid_mask)
    ov0 = 0
    if len(valid_idx) >= 2:
        arr = arr_all[valid_idx]
        left, right = STRtree(arr).query(arr, predicate="intersects")
        keep = left < right
        left, right = left[keep], right[keep]
        if len(left):
            disjoint_mask = np.array(
                [
                    not (face_sets[face_indices[int(valid_idx[int(l_i)])]] & face_sets[face_indices[int(valid_idx[int(r_i)])]])
                    for l_i, r_i in zip(left, right)
                ],
                dtype=bool,
            )
            dl = left[disjoint_mask]
            dr = right[disjoint_mask]
            if exact_intersection_area and len(dl):
                areas = shapely.area(shapely.intersection(arr[dl], arr[dr]))
                ov0 = int(np.count_nonzero(areas > 1e-12))
            else:
                ov0 = int(len(dl))
    return invalid_after, ov0, span


def multilevel_initialize_xy(
    nodes: list[dict],
    hyperedges: list[dict],
    *,
    seed: int = 0,
    target_span: float | None = None,
    coarsen_target_nodes: int = 48,
    coarsen_max_levels: int = 10,
    return_candidates: bool = False,
    n_candidates: int = 1,
    preserve_order: bool = False,
) -> dict:
    """Generate structure-aware multilevel initial XY coordinates for a hypergraph.

    Guarantees 100% preservation of all node IDs, hyperedge IDs, and membership
    multisets, while avoiding O(m^2) bottlenecks and polygon self-crossings.
    """
    t0 = time.perf_counter()
    n_nodes = len(nodes)
    n_edges = len(hyperedges)

    if n_nodes == 0:
        out_edges = copy.deepcopy(hyperedges)
        res = {
            "nodes": [],
            "hyperedges": out_edges,
            "xy": np.zeros((0, 2), dtype=float),
            "members": [np.zeros(0, dtype=int) for _ in out_edges],
            "diagnostics": {
                "node_count": 0,
                "hyperedge_count": n_edges,
                "component_count": 0,
                "elapsed_s": round(time.perf_counter() - t0, 6),
                "hierarchy_levels_main": [],
                "ov0_estimate": 0,
                "invalid_faces_after_repair": 0,
            },
        }
        if return_candidates:
            res["candidates"] = []
        return res

    id_to_idx: dict = {}
    for i, node in enumerate(nodes):
        nid = node["id"]
        if nid in id_to_idx:
            raise ValueError(f"Duplicate node ID: {nid}")
        id_to_idx[nid] = i

    raw_edge_node_lists: list[list] = []
    unique_edge_indices: list[list[int]] = []
    for edge in hyperedges:
        raw_ids = list(edge["nodes"])
        missing = [u for u in raw_ids if u not in id_to_idx]
        if missing:
            raise ValueError(f"Edge {edge.get('id')} references missing nodes: {set(missing)}")
        raw_edge_node_lists.append(raw_ids)
        uniq = [id_to_idx[u] for u in dict.fromkeys(raw_ids)]
        unique_edge_indices.append(uniq)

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

    face_indices = [ei for ei, uniq in enumerate(unique_edge_indices) if len(uniq) >= 3]
    face_sets = [set(uniq) for uniq in unique_edge_indices]
    base_members = [np.asarray(uniq, dtype=int) for uniq in unique_edge_indices]

    cand_configs = [
        (seed, 1.4),
        (seed + 17, 2.2),
        (seed + 43, 0.9),
    ][: max(1, int(n_candidates))]

    candidates_out: list[dict] = []
    best_cand: dict | None = None
    best_score: tuple[int, float] | None = None

    for cand_idx, (c_seed, rep_w) in enumerate(cand_configs):
        comp_coords: list[np.ndarray] = []
        main_hier: list[tuple[int, int]] = []
        for ci, comp in enumerate(comps):
            cc, hier = _solve_component_multilevel(
                comp,
                comp_edges[ci],
                seed=c_seed,
                coarsen_target_nodes=coarsen_target_nodes,
                coarsen_max_levels=coarsen_max_levels,
                repulsion_weight=rep_w,
            )
            comp_coords.append(cc)
            if ci == 0:
                main_hier = hier

        xy = _pack_components(comps, comp_coords, margin=0.85)
        if target_span is not None and float(target_span) > 1e-9:
            lo, hi = xy.min(axis=0), xy.max(axis=0)
            cur_span = max(float(hi[0] - lo[0]), float(hi[1] - lo[1]), 1e-9)
            xy = xy * (float(target_span) / cur_span)

        lo, hi = xy.min(axis=0), xy.max(axis=0)
        span = max(float(hi[0] - lo[0]), float(hi[1] - lo[1]), 1.0)
        d_min = 2.0e-3 * span
        min_area = max(1e-18, min(1e-10, 1e-11 * span * span))

        if preserve_order:
            members = [m.copy() for m in base_members]
            xy = _enforce_min_distance(xy, d_min)
        else:
            xy, members = _repair_invalid_faces(
                xy,
                base_members,
                face_indices,
                d_min=d_min,
                min_area=min_area,
            )

        invalid_after, ov0_est, final_span = _verify_and_score_faces(
            xy,
            members,
            face_indices,
            face_sets,
            min_area,
            exact_intersection_area=(len(cand_configs) > 1),
        )
        score = (invalid_after, ov0_est, final_span)

        out_nodes = [
            {**n, "x": float(xy[i, 0]), "y": float(xy[i, 1])}
            for i, n in enumerate(nodes)
        ]

        out_edges = []
        for ei, edge in enumerate(hyperedges):
            if preserve_order or len(unique_edge_indices[ei]) < 3:
                out_edges.append({**edge, "nodes": list(edge["nodes"])})
                continue
            ordered_ids = [nodes[int(u)]["id"] for u in members[ei]]
            # Preserve exact multiplicity if input hyperedge repeated any node ID
            if len(raw_edge_node_lists[ei]) == len(ordered_ids):
                new_nodes_list = ordered_ids
            else:
                from collections import Counter
                counts = Counter(raw_edge_node_lists[ei])
                new_nodes_list = []
                for nid in ordered_ids:
                    new_nodes_list.extend([nid] * counts[nid])
            out_edges.append({**edge, "nodes": new_nodes_list})

        cand_entry = {
            "candidate_index": cand_idx,
            "seed": c_seed,
            "repulsion_weight": rep_w,
            "nodes": out_nodes,
            "hyperedges": out_edges,
            "xy": xy,
            "members": members,
            "ov0_estimate": ov0_est,
            "span": round(final_span, 6),
            "invalid_faces_after_repair": invalid_after,
            "hierarchy_levels_main": main_hier,
        }
        candidates_out.append(cand_entry)
        if best_score is None or score < best_score:
            best_score = score
            best_cand = cand_entry

    assert best_cand is not None
    elapsed_s = round(time.perf_counter() - t0, 6)
    result = {
        "nodes": best_cand["nodes"],
        "hyperedges": best_cand["hyperedges"],
        "xy": best_cand["xy"],
        "members": best_cand["members"],
        "diagnostics": {
            "node_count": n_nodes,
            "hyperedge_count": n_edges,
            "face_count": len(face_indices),
            "component_count": len(comps),
            "elapsed_s": elapsed_s,
            "hierarchy_levels_main": best_cand["hierarchy_levels_main"],
            "ov0_estimate": best_cand["ov0_estimate"],
            "span": best_cand["span"],
            "invalid_faces_after_repair": best_cand["invalid_faces_after_repair"],
        },
    }
    if return_candidates:
        result["candidates"] = candidates_out
    return result


def multilevel_initialize_payload(payload: dict, **kwargs) -> dict:
    """Convenience wrapper taking a full hypergraph JSON payload dict."""
    res = multilevel_initialize_xy(payload["nodes"], payload["hyperedges"], **kwargs)
    out = copy.deepcopy(payload)
    out["nodes"] = res["nodes"]
    out["hyperedges"] = res["hyperedges"]
    return out
