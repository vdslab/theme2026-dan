"""Exact MILP and exhaustive-enumeration solvers for 2.5D polygon layering."""

from __future__ import annotations

from itertools import combinations, groupby, permutations, product
import math
import time

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix
import shapely
from shapely import STRtree
from shapely.affinity import affine_transform, translate
from shapely.geometry import Point, Polygon

from experiments.tree_optimization_comparison_01.review_results import evaluate, partitions
from experiments.visnotes_metrics import incidence_metrics, objective_value

AREA_TOLERANCE = 1e-9
PROJ_AREA_EPS = 1e-12
PENETRATION_MODES = ("inclusive", "strict")
ORDERINGS = ("cgl", "ext")
FORMULATIONS = ("enhanced", "legacy")


def maximal_cliques(size: int, overlaps: tuple[tuple[int, int], ...] | list[tuple[int, int]]):
    """Return adjacency sets and all maximal cliques of size >= 2 in overlap graph C."""
    adj = [set() for _ in range(size)]
    for a, b in overlaps:
        adj[a].add(b)
        adj[b].add(a)
    cliques: list[tuple[int, ...]] = []

    def bron_kerbosch(r_set: set[int], p_set: set[int], x_set: set[int]) -> None:
        if not p_set and not x_set:
            if len(r_set) >= 2:
                cliques.append(tuple(sorted(r_set)))
            return
        pivot = max(p_set | x_set, key=lambda v: len(p_set & adj[v]))
        for v in list(p_set - adj[pivot]):
            bron_kerbosch(r_set | {v}, p_set & adj[v], x_set & adj[v])
            p_set.remove(v)
            x_set.add(v)

    bron_kerbosch(set(), set(range(size)), set())
    return adj, cliques


def max_clique_size_induced(adj: list[set[int]], subset: list[int] | tuple[int, ...]) -> int:
    """Compute exact clique number omega(C[subset]) via pivoted Bron-Kerbosch."""
    if len(subset) <= 1:
        return len(subset)
    sub_set = set(subset)
    sub_adj = {v: adj[v] & sub_set for v in sub_set}
    best = 1

    def bron_kerbosch(r_len: int, p_set: set[int], x_set: set[int]) -> None:
        nonlocal best
        if r_len + len(p_set) <= best:
            return
        if not p_set and not x_set:
            if r_len > best:
                best = r_len
            return
        pivot = max(p_set | x_set, key=lambda v: len(p_set & sub_adj[v]))
        for v in list(p_set - sub_adj[pivot]):
            bron_kerbosch(r_len + 1, p_set & sub_adj[v], x_set & sub_adj[v])
            p_set.remove(v)
            x_set.add(v)

    bron_kerbosch(0, sub_set, set())
    return best


def extract_nonmember_faces(geometry) -> dict[object, tuple[int, ...]]:
    """Map shared vertex id -> sorted non-member valid face indices strictly containing (x_v, y_v)."""
    data = geometry.data
    xy = {node["id"]: (float(node["x"]), float(node["y"])) for node in data["nodes"]}
    valid_faces: list[tuple[int, Polygon]] = []
    for idx, edge in enumerate(data["hyperedges"]):
        ring = [pt for pt, _ in groupby(xy[nid] for nid in edge["nodes"])]
        if ring and ring[-1] == ring[0]:
            ring.pop()
        if len(ring) < 3:
            continue
        poly = Polygon(ring)
        if not poly.is_valid:
            poly = poly.buffer(0)
        if poly is not None and not poly.is_empty and poly.area > AREA_TOLERANCE:
            valid_faces.append((idx, poly))
    if not valid_faces:
        return {}

    tree = STRtree([poly for _, poly in valid_faces])
    node_map = {node["id"]: node for node in data["nodes"]}
    edges_by_node: dict[object, set[int]] = {node["id"]: set() for node in data["nodes"]}
    for idx, edge in enumerate(data["hyperedges"]):
        for nid in set(edge["nodes"]):
            edges_by_node[nid].add(idx)

    nonmembers: dict[object, tuple[int, ...]] = {}
    for nid, inc_set in edges_by_node.items():
        if len(inc_set) < 2:
            continue
        node = node_map[nid]
        hits = tree.query(Point(float(node["x"]), float(node["y"])), predicate="within")
        nms = tuple(sorted(valid_faces[pos][0] for pos in hits if valid_faces[pos][0] not in inc_set))
        if nms:
            nonmembers[nid] = nms
    return nonmembers


def penetration_breakdown(geometry, levels, nonmembers: dict | None = None) -> dict[str, int]:
    """Count strict interior, boundary-layer coincidence, and inclusive penetrations."""
    if nonmembers is None:
        nonmembers = extract_nonmember_faces(geometry)
    if not nonmembers:
        return {"strict": 0, "boundary": 0, "inclusive": 0}
    edges_by_node: dict[object, list[int]] = {node["id"]: [] for node in geometry.data["nodes"]}
    for idx, edge in enumerate(geometry.data["hyperedges"]):
        for nid in set(edge["nodes"]):
            edges_by_node[nid].append(idx)

    strict = 0
    boundary = 0
    for nid, nms in nonmembers.items():
        inc_layers = [int(levels[e]) for e in edges_by_node[nid]]
        lo, hi = min(inc_layers), max(inc_layers)
        if lo >= hi:
            continue
        for f in nms:
            fz = int(levels[f])
            if lo < fz < hi:
                strict += 1
            elif fz == lo or fz == hi:
                boundary += 1
    return {"strict": strict, "boundary": boundary, "inclusive": strict + boundary}


def precompute_proj4_table(geometry, cap: int) -> dict:
    """Precompute 35-deg 4-azimuth non-sharing conflict counts indexed by |z_i - z_j|."""
    data = geometry.data
    xy = {node["id"]: (float(node["x"]), float(node["y"])) for node in data["nodes"]}
    if not xy:
        return {"cap": cap, "pairs": np.empty((0, 2), dtype=np.int64), "counts": np.zeros((0, cap), dtype=np.int64)}
    pts = np.asarray(list(xy.values()), dtype=float)
    center = (pts.max(axis=0) + pts.min(axis=0)) / 2.0
    span = float(max(np.ptp(pts, axis=0))) or 1.0
    normalized = {nid: ((x - center[0]) / span, (y - center[1]) / span) for nid, (x, y) in xy.items()}

    faces: list[tuple[int, Polygon]] = []
    for idx, edge in enumerate(data["hyperedges"]):
        if len(set(edge["nodes"])) < 3:
            continue
        ring = [pt for pt, _ in groupby(normalized[nid] for nid in edge["nodes"])]
        if ring and ring[-1] == ring[0]:
            ring.pop()
        if len(set(ring)) < 3:
            continue
        poly = Polygon(ring)
        if not poly.is_valid:
            poly = poly.buffer(0)
        if poly is not None and not poly.is_empty and poly.area > 0.0:
            faces.append((idx, poly))

    n_faces = len(faces)
    if n_faces < 2:
        return {"cap": cap, "pairs": np.empty((0, 2), dtype=np.int64), "counts": np.zeros((0, cap), dtype=np.int64)}

    shared = np.zeros((geometry.size, geometry.size), dtype=bool)
    for i, j, count in geometry.pair_counts:
        if count:
            shared[i, j] = True
            shared[j, i] = True

    face_eids = np.asarray([idx for idx, _ in faces], dtype=np.int64)
    a_idx, b_idx = np.triu_indices(n_faces, k=1)
    nonshare = ~shared[face_eids[a_idx], face_eids[b_idx]]
    if not np.any(nonshare):
        return {"cap": cap, "pairs": np.empty((0, 2), dtype=np.int64), "counts": np.zeros((0, cap), dtype=np.int64)}

    pitch = math.radians(35.0)
    z_step_norm = math.cos(pitch) / 100.0
    max_shift = max(0, cap - 1) * z_step_norm

    def oblique_table(azimuth: float) -> np.ndarray:
        yaw = math.radians(azimuth)
        a, b = -math.sin(yaw), math.cos(yaw)
        d, e = -math.cos(yaw) * math.sin(pitch), -math.sin(yaw) * math.sin(pitch)
        base_polys = [affine_transform(poly, [a, b, d, e, 0.0, 0.0]) for _, poly in faces]
        bounds = np.array([p.bounds for p in base_polys])
        u_min, v_min, u_max, v_max = bounds[:, 0], bounds[:, 1], bounds[:, 2], bounds[:, 3]
        uv_ov = (
            (u_min[a_idx] <= u_max[b_idx])
            & (u_min[b_idx] <= u_max[a_idx])
            & (v_min[a_idx] <= v_max[b_idx] + max_shift)
            & (v_min[b_idx] <= v_max[a_idx] + max_shift)
            & nonshare
        )
        cand = np.flatnonzero(uv_ov)
        table = np.zeros((len(a_idx), 2 * cap - 1), dtype=np.int64)
        if not len(cand):
            return table
        shapes = np.asarray(base_polys, dtype=object)
        for dz in range(-(cap - 1), cap):
            sh = dz * z_step_norm
            mask = (v_min[a_idx[cand]] + sh <= v_max[b_idx[cand]]) & (v_min[b_idx[cand]] <= v_max[a_idx[cand]] + sh)
            sub = cand[mask]
            if len(sub):
                pa = [translate(shapes[i], yoff=sh) for i in a_idx[sub]]
                pb = shapes[b_idx[sub]]
                inter = shapely.intersection(pa, pb)
                table[sub, dz + (cap - 1)] = (shapely.area(inter) > PROJ_AREA_EPS).astype(np.int64)
        return table

    t45 = oblique_table(45.0)
    t135 = oblique_table(135.0)
    # 180-deg reflection symmetry makes 4-dir counts symmetric in |z_i - z_j|.
    counts4 = t45 + t45[:, ::-1] + t135 + t135[:, ::-1]
    offset = cap - 1
    nonneg_counts = counts4[:, offset:]  # shape [n_pairs, cap], column d = |z_i - z_j|
    keep = nonneg_counts.any(axis=1)
    pairs = np.column_stack((face_eids[a_idx[keep]], face_eids[b_idx[keep]])) if np.any(keep) else np.empty((0, 2), dtype=np.int64)
    return {"cap": cap, "pairs": pairs, "counts": nonneg_counts[keep]}


def proj35_4dir_penalty(proj4_table: dict, levels) -> float:
    """Compute unweighted 4-direction mean FP count (0.25 * sum_{4 dirs} FP)."""
    pairs = proj4_table["pairs"]
    if not len(pairs):
        return 0.0
    lv = np.asarray(levels, dtype=np.int64)
    dz = np.abs(lv[pairs[:, 0]] - lv[pairs[:, 1]])
    rows = np.arange(len(pairs), dtype=np.int64)
    return 0.25 * float(proj4_table["counts"][rows, dz].sum())


def evaluate_exact_objective(
    geometry, levels, objective: str, alpha: float, beta: float,
    *, gamma: float = 0.0, penetration_mode: str = "inclusive",
    proj4_weight: float = 0.0, nonmembers: dict | None = None, proj4_table: dict | None = None,
) -> tuple[float, dict]:
    """Evaluate exact 3D + optional proj35_4dir objective and return (value, details)."""
    if penetration_mode not in PENETRATION_MODES:
        raise ValueError(f"Unknown penetration_mode {penetration_mode!r}")
    metrics = evaluate(geometry, levels)
    if objective == "degree-span":
        metrics.update(incidence_metrics(geometry, levels))
    value = objective_value(metrics, objective, alpha, beta)
    p_info = penetration_breakdown(geometry, levels, nonmembers)
    metrics["strict_penetration_count"] = p_info["strict"]
    metrics["boundary_penetration_count"] = p_info["boundary"]
    metrics["pillar_penetration_count"] = p_info["inclusive"]
    if gamma:
        value += gamma * p_info[penetration_mode]
    if proj4_weight:
        if proj4_table is None:
            raise ValueError("proj4_table is required when proj4_weight > 0")
        p4 = proj35_4dir_penalty(proj4_table, levels)
        metrics["proj35_4dir_mean_fp"] = p4
        value += proj4_weight * p4
    return value, metrics


def exhaustive_optimum(
    geometry, cap, objective, alpha, beta,
    *, gamma: float = 0.0, penetration_mode: str = "inclusive",
    proj4_weight: float = 0.0, proj4_table: dict | None = None,
):
    """Enumerate all feasible layouts up to 6 edges (including non-compact if proj4_weight > 0)."""
    if not 1 <= geometry.size <= 6:
        raise ValueError("the exhaustive oracle is for layouts with at most six hyperedges")
    nonmembers = extract_nonmember_faces(geometry) if gamma > 0 else {}
    if proj4_weight > 0 and proj4_table is None:
        proj4_table = precompute_proj4_table(geometry, cap)

    best = None
    feasible_count = 0
    if proj4_weight > 0:
        for levels in product(range(cap), repeat=geometry.size):
            if any(levels[i] == levels[j] for i, j in geometry.overlaps):
                continue
            value, _ = evaluate_exact_objective(
                geometry, levels, objective, alpha, beta,
                gamma=gamma, penetration_mode=penetration_mode,
                proj4_weight=proj4_weight, nonmembers=nonmembers, proj4_table=proj4_table,
            )
            candidate = value, tuple(levels)
            if best is None or candidate < best:
                best = candidate
            feasible_count += 1
    else:
        for blocks, used in partitions(geometry.size):
            if used > cap or any(blocks[i] == blocks[j] for i, j in geometry.overlaps):
                continue
            for ordering in permutations(range(used)):
                levels = tuple(ordering[block] for block in blocks)
                value, _ = evaluate_exact_objective(
                    geometry, levels, objective, alpha, beta,
                    gamma=gamma, penetration_mode=penetration_mode,
                    proj4_weight=0.0, nonmembers=nonmembers,
                )
                candidate = value, levels
                if best is None or candidate < best:
                    best = candidate
                feasible_count += 1
    if best is None:
        raise ValueError(f"no feasible compact layout with cap {cap}")
    return {"feasible_count": feasible_count, "value": best[0], "layers": best[1]}


def milp_optimum(
    geometry, cap, objective, alpha, beta, time_budget,
    *, gamma: float = 0.0, penetration_mode: str = "inclusive",
    proj4_weight: float = 0.0, proj4_table: dict | None = None,
    formulation: str = "enhanced", ordering: str | None = None,
    use_cuts: bool | None = None, symmetry_break: bool | None = None,
    lp_only: bool = False, mip_rel_gap: float = 0.0, compute_root_lp: bool = False,
):
    """Solve or lower-bound the 2.5D layering objective with HiGHS MILP."""
    if formulation not in FORMULATIONS:
        raise ValueError(f"Unknown formulation {formulation!r}")
    if penetration_mode not in PENETRATION_MODES:
        raise ValueError(f"Unknown penetration_mode {penetration_mode!r}")
    if cap < 1:
        raise ValueError("cap must be >= 1")

    if ordering is None:
        ordering = "cgl" if formulation == "enhanced" else "ext"
    if ordering not in ORDERINGS:
        raise ValueError(f"Unknown ordering {ordering!r}")
    if use_cuts is None:
        use_cuts = formulation == "enhanced"
    if symmetry_break is None:
        symmetry_break = formulation == "enhanced"

    started = time.perf_counter()
    size = geometry.size
    highest = cap - 1
    adj, cliques = maximal_cliques(size, geometry.overlaps)
    max_q = max((len(q) for q in cliques), default=1 if size else 0)
    if max_q > cap:
        return {
            "status": 2,
            "message": f"Infeasible: clique size {max_q} exceeds cap {cap}",
            "lower_bound": None,
            "solver_relative_gap": None,
            "root_lp_bound": None,
            "elapsed_seconds": time.perf_counter() - started,
        }

    if cap == 1:
        levels = (0,) * size
        nonmembers = extract_nonmember_faces(geometry) if gamma > 0 else {}
        if proj4_weight > 0 and proj4_table is None:
            proj4_table = precompute_proj4_table(geometry, cap)
        val, metrics = evaluate_exact_objective(
            geometry, levels, objective, alpha, beta,
            gamma=gamma, penetration_mode=penetration_mode,
            proj4_weight=proj4_weight, nonmembers=nonmembers, proj4_table=proj4_table,
        )
        return {
            "status": 0,
            "message": "Trivial optimal solution at cap=1",
            "lower_bound": val,
            "root_lp_bound": val,
            "solver_relative_gap": 0.0,
            "value": val,
            "reported_value": val,
            "layers": levels,
            "metrics": metrics,
            "elapsed_seconds": time.perf_counter() - started,
        }

    costs: list[float] = []
    lower_bounds: list[float] = []
    upper_bounds: list[float] = []
    integrality: list[int] = []
    rows: list[int] = []
    columns: list[int] = []
    values: list[float] = []
    lower_limits: list[float] = []
    upper_limits: list[float] = []

    def add_variable(low: float, high: float, cost: float = 0.0, integ: int = 0) -> int:
        index = len(costs)
        costs.append(float(cost))
        lower_bounds.append(float(low))
        upper_bounds.append(float(high))
        integrality.append(int(integ))
        return index

    def add_row(coefficients, low: float = -math.inf, high: float = math.inf) -> None:
        row_idx = len(lower_limits)
        for index, coefficient in coefficients:
            if coefficient:
                rows.append(row_idx)
                columns.append(index)
                values.append(float(coefficient))
        lower_limits.append(float(low))
        upper_limits.append(float(high))

    use_cgl = ordering == "cgl"
    # When CGL is active, z_i = sum_k u_{i,k} and x_{i,k} are implied integers from binary u_{i,k}.
    z_vars = [add_variable(0.0, float(highest), 0.0, 0 if use_cgl else 1) for _ in range(size)]
    if use_cgl:
        u_vars = [[add_variable(0.0, 1.0, 0.0, 1) for _ in range(cap - 1)] for _ in range(size)]
        x_vars = [[add_variable(0.0, 1.0, 0.0, 0) for _ in range(cap)] for _ in range(size)]
        for i in range(size):
            for k in range(cap - 2):
                add_row([(u_vars[i][k + 1], 1.0), (u_vars[i][k], -1.0)], high=0.0)
            add_row([(x_vars[i][0], 1.0), (u_vars[i][0], 1.0)], low=1.0, high=1.0)
            for k in range(1, cap - 1):
                add_row([(x_vars[i][k], 1.0), (u_vars[i][k - 1], -1.0), (u_vars[i][k], 1.0)], low=0.0, high=0.0)
            add_row([(x_vars[i][cap - 1], 1.0), (u_vars[i][cap - 2], -1.0)], low=0.0, high=0.0)
            add_row([(z_vars[i], -1.0), *((u_vars[i][k], 1.0) for k in range(cap - 1))], low=0.0, high=0.0)
    else:
        x_vars = [[add_variable(0.0, 1.0, 0.0, 1) for _ in range(cap)] for _ in range(size)]
        u_vars = [[add_variable(0.0, 1.0, 0.0, 0) for _ in range(cap - 1)] for _ in range(size)]
        for i in range(size):
            add_row([(x_vars[i][k], 1.0) for k in range(cap)], low=1.0, high=1.0)
            add_row([(z_vars[i], -1.0), *((x_vars[i][k], float(k)) for k in range(cap))], low=0.0, high=0.0)
            for k in range(1, cap):
                add_row([(u_vars[i][k - 1], -1.0), *((x_vars[i][l], 1.0) for l in range(k, cap))], low=0.0, high=0.0)

    # Overlap / maximal-clique coloring constraints
    if use_cuts and cliques:
        covered: set[tuple[int, int]] = set()
        for q in cliques:
            is_full = len(q) == cap
            for k in range(cap):
                add_row([(x_vars[i][k], 1.0) for i in q], low=1.0 if is_full else -math.inf, high=1.0)
            for a, b in combinations(q, 2):
                covered.add((a, b))
        for i, j in geometry.overlaps:
            if (i, j) not in covered:
                for k in range(cap):
                    add_row([(x_vars[i][k], 1.0), (x_vars[j][k], 1.0)], high=1.0)
    else:
        for i, j in geometry.overlaps:
            for k in range(cap):
                add_row([(x_vars[i][k], 1.0), (x_vars[j][k], 1.0)], high=1.0)

    # Z-inversion symmetry breaking (z -> K - 1 - z preserves B, F_scaled, P(z), and proj35_4dir)
    if symmetry_break and size >= 1 and cap >= 2:
        if cliques:
            max_q_tuple = max(cliques, key=len)
            e0 = max(max_q_tuple, key=lambda e: (len(adj[e]), -e))
            e1 = max((e for e in max_q_tuple if e != e0), key=lambda e: (len(adj[e]), -e))
        elif geometry.overlaps:
            e0, e1 = geometry.overlaps[0]
        else:
            e0, e1 = 0, None
        half = (cap - 1) // 2
        if cap % 2 == 0:
            add_row([(u_vars[e0][cap // 2 - 1], 1.0)], high=0.0)
        else:
            add_row([(u_vars[e0][half], 1.0)], high=0.0)
            if e1 is not None and cap >= 3:
                big_m = highest - (half - 1)
                add_row([(z_vars[e1], 1.0), (x_vars[e0][half], float(big_m))], high=float(highest))

    # Build node incidence map
    edges_by_node: dict[object, list[int]] = {node["id"]: [] for node in geometry.data["nodes"]}
    for idx_e, edge in enumerate(geometry.data["hyperedges"]):
        for nid in set(edge["nodes"]):
            edges_by_node[nid].append(idx_e)

    # Quadratic distance term F_scaled(z)
    squared_weight = 1.0 if objective == "squared" else alpha if objective == "hybrid" else 0.0
    overlap_set = set(geometry.overlaps)
    w_map = {(i, j): shared + geometry.reg for i, j, shared in geometry.pair_counts}
    sq_vars: dict[tuple[int, int], int] = {}
    if squared_weight:
        for i, j, shared in geometry.pair_counts:
            cost = 2.0 * geometry.scale * (shared + geometry.reg) * squared_weight
            if cost <= 0:
                continue
            lb_sq = 1.0 if (use_cuts and (i, j) in overlap_set) else 0.0
            sq = add_variable(lb_sq, float(highest ** 2), cost, 0)
            sq_vars[(i, j)] = sq
            for gap in range(-highest, highest):
                if use_cuts and (i, j) in overlap_set and gap in (-1, 0):
                    continue
                slope = 2 * gap + 1
                add_row([(z_vars[i], float(slope)), (z_vars[j], float(-slope)), (sq, -1.0)], high=float(gap * (gap + 1)))

        if use_cuts:
            seen_clique_cuts: set[tuple[int, ...]] = set()

            def add_clique_quad_cuts(q_nodes) -> None:
                q_tuple = tuple(sorted(q_nodes))
                qn = len(q_tuple)
                if qn < 3 or q_tuple in seen_clique_cuts:
                    return
                seen_clique_cuts.add(q_tuple)
                pairs_q = [(a, b) for a, b in combinations(q_tuple, 2) if (a, b) in sq_vars]
                if len(pairs_q) != qn * (qn - 1) // 2:
                    return
                rhs = qn * qn * (qn * qn - 1) / 12.0
                add_row([(sq_vars[p], 1.0) for p in pairs_q], low=rhs)
                sub_w = np.zeros((qn, qn), dtype=float)
                for ia, a in enumerate(q_tuple):
                    for ib in range(ia + 1, qn):
                        b = q_tuple[ib]
                        w_val = w_map[(a, b)]
                        sub_w[ia, ib] = sub_w[ib, ia] = w_val
                lap = np.diag(sub_w.sum(axis=1)) - sub_w
                lam2 = max(0.0, float(np.linalg.eigvalsh(lap)[1]))
                if lam2 > 1e-9:
                    w_rhs = lam2 * qn * (qn * qn - 1) / 12.0
                    add_row([(sq_vars[p], float(w_map[p])) for p in pairs_q], low=w_rhs)

            shared_pair_set = {(i, j) for i, j, s in geometry.pair_counts if s >= 1}
            for q in cliques:
                add_clique_quad_cuts(q)
                if len(q) >= 4:
                    q_idx = {e: idx for idx, e in enumerate(q)}
                    sub_ov = [(q_idx[a], q_idx[b]) for a, b in combinations(q, 2) if (a, b) in shared_pair_set]
                    if sub_ov:
                        _, sub_cliques = maximal_cliques(len(q), sub_ov)
                        for sc in sub_cliques:
                            add_clique_quad_cuts([q[idx] for idx in sc])

            for inc in edges_by_node.values():
                if len(inc) < 3:
                    continue
                inc_sorted = sorted(set(inc))
                inc_map = {e: idx for idx, e in enumerate(inc_sorted)}
                sub_ov = [(inc_map[a], inc_map[b]) for a, b in combinations(inc_sorted, 2) if (a, b) in overlap_set]
                if sub_ov:
                    _, v_cliques = maximal_cliques(len(inc_sorted), sub_ov)
                    for vc in v_cliques:
                        add_clique_quad_cuts([inc_sorted[idx] for idx in vc])

    # Vertex spans, layer-wise interval bounds, sandwich cuts, and P(z) linearization
    nonmembers = extract_nonmember_faces(geometry) if gamma > 0 else {}
    vertex_clique_span_lb = 0
    need_layer_spans = use_cgl or use_cuts or (gamma > 0)
    need_spans = (objective != "squared") or (gamma > 0) or use_cuts
    if need_spans:
        for node in geometry.data["nodes"]:
            nid = node["id"]
            inc = edges_by_node[nid]
            d_v = len(inc)
            if d_v < 2:
                continue
            q_v = max_clique_size_induced(adj, inc) if use_cuts else 1
            if q_v > cap:
                return {
                    "status": 2,
                    "message": f"Infeasible: vertex {nid} clique size {q_v} exceeds cap {cap}",
                    "lower_bound": None,
                    "solver_relative_gap": None,
                    "root_lp_bound": None,
                    "elapsed_seconds": time.perf_counter() - started,
                }
            vertex_clique_span_lb += q_v - 1
            span_cost = 1.0 if objective != "squared" else 0.0
            span_lb = float(q_v - 1) if use_cuts else 0.0
            span = add_variable(span_lb, float(highest), span_cost, 0)

            if need_layer_spans:
                l_vars: list[int] = []
                u_v_vars: list[int] = []
                for k in range(1, cap):
                    l_ub = 0.0 if (use_cuts and k > cap - q_v) else 1.0
                    u_lb = 1.0 if (use_cuts and k <= q_v - 1) else 0.0
                    lv = add_variable(0.0, l_ub, 0.0, 0)
                    uv = add_variable(u_lb, 1.0, 0.0, 0)
                    l_vars.append(lv)
                    u_v_vars.append(uv)
                    for i in inc:
                        add_row([(lv, 1.0), (u_vars[i][k - 1], -1.0)], high=0.0)
                        add_row([(uv, -1.0), (u_vars[i][k - 1], 1.0)], high=0.0)
                for k in range(cap - 2):
                    add_row([(l_vars[k + 1], 1.0), (l_vars[k], -1.0)], high=0.0)
                    add_row([(u_v_vars[k + 1], 1.0), (u_v_vars[k], -1.0)], high=0.0)
                if use_cuts and q_v >= 2:
                    for k in range(1, cap - q_v + 1):
                        add_row([(l_vars[k - 1], 1.0), (u_v_vars[k + q_v - 2], -1.0)], high=0.0)
                add_row(
                    [(span, -1.0), *((u_v_vars[k], 1.0) for k in range(cap - 1)), *((l_vars[k], -1.0) for k in range(cap - 1))],
                    low=0.0, high=0.0,
                )
            else:
                for i, j in combinations(inc, 2):
                    add_row([(z_vars[i], 1.0), (z_vars[j], -1.0), (span, -1.0)], high=0.0)
                    add_row([(z_vars[i], -1.0), (z_vars[j], 1.0), (span, -1.0)], high=0.0)

            need_span_sq = (objective == "degree-span" and beta > 0) or (use_cuts and squared_weight > 0 and d_v >= 3)
            if need_span_sq:
                span_sq_cost = beta * d_v if (objective == "degree-span" and beta > 0) else 0.0
                span_sq_lb = float((q_v - 1) ** 2) if use_cuts else 0.0
                span_sq = add_variable(span_sq_lb, float(highest ** 2), span_sq_cost, 0)
                for gap in range(max(0, q_v - 1) if use_cuts else 0, highest):
                    add_row([(span, float(2 * gap + 1)), (span_sq, -1.0)], high=float(gap * (gap + 1)))
                if use_cuts and squared_weight > 0 and d_v >= 3:
                    pairs_v = [(min(a, b), max(a, b)) for a, b in combinations(inc, 2)]
                    if all(p in sq_vars for p in pairs_v):
                        add_row([(sq_vars[p], 1.0) for p in pairs_v] + [(span_sq, -0.5 * d_v)], low=0.0)

            if gamma > 0 and nid in nonmembers:
                nms = nonmembers[nid]
                if penetration_mode == "strict":
                    if cap >= 3:
                        for f in nms:
                            for k in range(1, cap - 1):
                                p_k = add_var = add_variable(0.0, 1.0, float(gamma), 0)
                                add_row(
                                    [(p_k, 1.0), (x_vars[f][k], -1.0), (u_v_vars[k], -1.0), (l_vars[k - 1], 1.0)],
                                    low=-1.0,
                                )
                else:
                    if use_cuts and q_v >= 2:
                        pi_v = None
                    else:
                        pi_v = add_variable(0.0, 1.0, 0.0, 1)
                        for k in range(cap - 1):
                            add_row([(u_v_vars[k], 1.0), (l_vars[k], -1.0), (pi_v, -1.0)], high=0.0)
                    for f in nms:
                        for k in range(cap):
                            p_k = add_variable(0.0, 1.0, float(gamma), 0)
                            coeffs = [(p_k, 1.0), (x_vars[f][k], -1.0)]
                            rhs = -1.0
                            if k >= 1:
                                coeffs.append((u_v_vars[k - 1], -1.0))
                            else:
                                rhs += 1.0
                            if k + 1 <= cap - 1:
                                coeffs.append((l_vars[k], 1.0))
                            if pi_v is not None:
                                coeffs.append((pi_v, -1.0))
                                rhs -= 1.0
                            add_row(coeffs, low=rhs)

    # Distance-binary linearization for proj35_4dir
    proj4_pair_count = 0
    if proj4_weight > 0:
        if proj4_table is None:
            proj4_table = precompute_proj4_table(geometry, cap)
        pairs_p4 = proj4_table["pairs"]
        counts_p4 = proj4_table["counts"]
        proj4_pair_count = len(pairs_p4)
        for row_idx in range(proj4_pair_count):
            ei, ej = int(pairs_p4[row_idx, 0]), int(pairs_p4[row_idx, 1])
            pair = (min(ei, ej), max(ei, ej))
            d_min = 1 if pair in overlap_set else 0
            deltas: dict[int, int] = {}
            for d in range(d_min, cap):
                cnt = int(counts_p4[row_idx, d])
                deltas[d] = add_variable(0.0, 1.0, 0.25 * proj4_weight * cnt, 0)
            add_row([(deltas[d], 1.0) for d in range(d_min, cap)], low=1.0, high=1.0)
            for d in range(d_min, cap):
                for k in range(cap):
                    coeffs = [(deltas[d], 1.0), (x_vars[ei][k], -1.0)]
                    if d == 0:
                        coeffs.append((x_vars[ej][k], -1.0))
                    else:
                        if k - d >= 0:
                            coeffs.append((x_vars[ej][k - d], -1.0))
                        if k + d < cap:
                            coeffs.append((x_vars[ej][k + d], -1.0))
                    add_row(coeffs, low=-1.0)

    matrix = coo_matrix((values, (rows, columns)), shape=(len(lower_limits), len(costs))).tocsc()
    bounds_obj = Bounds(np.array(lower_bounds, dtype=float), np.array(upper_bounds, dtype=float))
    constraints_obj = LinearConstraint(matrix, lower_limits, upper_limits)

    root_lp_bound = None
    if lp_only or compute_root_lp:
        lp_res = milp(
            costs,
            integrality=np.zeros(len(costs), dtype=int),
            bounds=bounds_obj,
            constraints=constraints_obj,
            options={"time_limit": time_budget},
        )
        if lp_res.success:
            root_lp_bound = float(lp_res.fun)
        if lp_only:
            return {
                "status": int(lp_res.status),
                "message": str(lp_res.message),
                "lower_bound": root_lp_bound,
                "root_lp_bound": root_lp_bound,
                "solver_relative_gap": None,
                "n_vars": len(costs),
                "n_binary": 0,
                "n_integer": 0,
                "n_constraints": len(lower_limits),
                "formulation": formulation,
                "ordering": ordering,
                "use_cuts": use_cuts,
                "symmetry_break": symmetry_break,
                "penetration_mode": penetration_mode,
                "gamma": gamma,
                "proj4_weight": proj4_weight,
                "clique_count": len(cliques),
                "max_clique_size": max_q,
                "vertex_clique_span_lb": vertex_clique_span_lb,
                "penetration_pair_count": sum(len(v) for v in nonmembers.values()),
                "proj4_pair_count": proj4_pair_count,
                "elapsed_seconds": time.perf_counter() - started,
            }

    remaining_budget = max(0.05, float(time_budget) - (time.perf_counter() - started)) if compute_root_lp else time_budget
    result = milp(
        costs,
        integrality=integrality,
        bounds=bounds_obj,
        constraints=constraints_obj,
        options={"time_limit": remaining_budget, "mip_rel_gap": mip_rel_gap},
    )
    info = {
        "status": int(result.status),
        "message": str(result.message),
        "n_vars": len(costs),
        "n_binary": sum(1 for lb, ub, it in zip(lower_bounds, upper_bounds, integrality) if it == 1 and lb == 0.0 and ub == 1.0),
        "n_integer": sum(1 for it in integrality if it == 1),
        "n_constraints": len(lower_limits),
        "formulation": formulation,
        "ordering": ordering,
        "use_cuts": use_cuts,
        "symmetry_break": symmetry_break,
        "penetration_mode": penetration_mode,
        "gamma": gamma,
        "proj4_weight": proj4_weight,
        "clique_count": len(cliques),
        "max_clique_size": max_q,
        "vertex_clique_span_lb": vertex_clique_span_lb,
        "penetration_pair_count": sum(len(v) for v in nonmembers.values()),
        "proj4_pair_count": proj4_pair_count,
        "root_lp_bound": root_lp_bound,
    }
    dual_bound = getattr(result, "mip_dual_bound", None)
    if dual_bound is not None and math.isfinite(dual_bound):
        info["lower_bound"] = float(dual_bound)
    elif result.status == 0 and result.success:
        info["lower_bound"] = float(result.fun)
    else:
        info["lower_bound"] = root_lp_bound
    gap = getattr(result, "mip_gap", None)
    info["solver_relative_gap"] = float(gap) if gap is not None and math.isfinite(gap) else None

    if result.x is not None and result.status in (0, 1):
        integer_levels = tuple(round(float(value)) for value in result.x[:size])
        if any(
            not 0 <= height < cap or abs(float(raw) - height) > 1e-6
            for height, raw in zip(integer_levels, result.x[:size])
        ) or any(integer_levels[i] == integer_levels[j] for i, j in geometry.overlaps):
            raise ValueError("MILP returned an invalid layout")

        raw_value, raw_metrics = evaluate_exact_objective(
            geometry, integer_levels, objective, alpha, beta,
            gamma=gamma, penetration_mode=penetration_mode,
            proj4_weight=proj4_weight, nonmembers=nonmembers, proj4_table=proj4_table,
        )
        if result.status == 0:
            if not math.isclose(raw_value, float(result.fun), rel_tol=1e-7, abs_tol=1e-5):
                raise ValueError(f"recomputed objective {raw_value} differs from MILP objective {result.fun}")
        elif raw_value > float(result.fun) + max(1e-3, 1e-4 * abs(float(result.fun))):
            raise ValueError(f"recomputed objective {raw_value} exceeds MILP incumbent {result.fun}")

        if proj4_weight == 0:
            ranks = {height: index for index, height in enumerate(sorted(set(integer_levels)))}
            levels = tuple(ranks[height] for height in integer_levels)
            value, metrics = evaluate_exact_objective(
                geometry, levels, objective, alpha, beta,
                gamma=gamma, penetration_mode=penetration_mode,
                proj4_weight=0.0, nonmembers=nonmembers,
            )
            if value > raw_value + 1e-6:
                raise ValueError("compaction increased objective")
        else:
            levels = integer_levels
            value, metrics = raw_value, raw_metrics
        info.update(
            value=value,
            raw_value=raw_value,
            layers=levels,
            reported_value=float(result.fun),
            metrics=metrics,
        )
    info["elapsed_seconds"] = time.perf_counter() - started
    return info


def verify_optimum(
    geometry, cap, objective, alpha, beta, time_budget,
    *, gamma: float = 0.0, penetration_mode: str = "inclusive",
    proj4_weight: float = 0.0, proj4_table: dict | None = None,
    **milp_kwargs,
):
    """Cross-check MILP optimum against exhaustive enumeration on small fixtures."""
    if not 1 <= geometry.size <= 6:
        raise ValueError("the exhaustive oracle is for layouts with at most six hyperedges")
    if proj4_weight > 0 and proj4_table is None:
        proj4_table = precompute_proj4_table(geometry, cap)
    exact = exhaustive_optimum(
        geometry, cap, objective, alpha, beta,
        gamma=gamma, penetration_mode=penetration_mode,
        proj4_weight=proj4_weight, proj4_table=proj4_table,
    )
    if gamma == 0.0 and proj4_weight == 0.0 and not milp_kwargs:
        highs = milp_optimum(geometry, cap, objective, alpha, beta, time_budget)
    else:
        highs = milp_optimum(
            geometry, cap, objective, alpha, beta, time_budget,
            gamma=gamma, penetration_mode=penetration_mode,
            proj4_weight=proj4_weight, proj4_table=proj4_table,
            **milp_kwargs,
        )
    if highs["status"] not in (0, 1):
        raise ValueError(f"HiGHS failed for an exhaustive problem with known feasible assignments: {highs['message']}")
    if highs["status"] == 0 and not math.isclose(exact["value"], highs["value"], rel_tol=1e-8, abs_tol=1e-6):
        raise ValueError(f"exhaustive enumeration and MILP disagree at cap {cap}")
    return {"enumeration": exact, "milp": highs}
