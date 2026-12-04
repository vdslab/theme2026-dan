"""Option 2: Prototype objective penalties (non-sharing Z-separation and 35-deg projection FP) + no-shift comparison."""

from __future__ import annotations

import csv
from dataclasses import asdict, dataclass
import math
from pathlib import Path
import random
from statistics import median
import sys
from time import monotonic, perf_counter

import numpy as np
import shapely
from shapely import STRtree
from shapely.affinity import affine_transform, translate

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.tree_optimization_comparison_01.review_results import (
    close,
    evaluate,
    make_geometry,
    read_json,
)
from experiments.visnotes_metrics import check_report_metrics, read_layout_metrics
from experiments.visnotes_revision_bench_01.run_experiment import (
    AZIMUTH,
    DATASETS,
    PROJ_AREA_EPS,
    REG,
    compute_all_projections,
    independent_penetration_and_spans,
    prepare_projection_context,
    root_relative,
    save_json,
)
from solve_layers_compact import (
    Config,
    Objective,
    align_layers_z,
    check_layout,
    initial_coloring,
    search_stage,
)
from solve_layers_tree import prepare_problem

OPTION2_DATASETS: tuple[str, ...] = (
    "dblp_tvcg",
    "cleaned_masuta",
    "organ_hematolymphoid",
    "organ_urologic",
    "organ_gynecologic",
)


@dataclass(frozen=True)
class Option2Condition:
    name: str
    mode: str  # "none", "sep_ov2d", "sep_prox03", "proj35_fp", "proj35_4dir_fp"
    weight: float
    sep_target: int = 2
    moves: tuple[str, ...] = ("move", "kempe", "swap", "shift")
    z_align: bool = True
    alpha: float = 0.25
    gamma: float = 0.25


OPTION2_CONDITIONS: tuple[Option2Condition, ...] = (
    Option2Condition("base_py", mode="none", weight=0.0, moves=("move", "kempe", "swap", "shift"), z_align=True),
    Option2Condition("base_noshift", mode="none", weight=0.0, moves=("move", "kempe", "swap"), z_align=True),
    Option2Condition("sep_ov2d_w10", mode="sep_ov2d", weight=1.0, sep_target=2, moves=("move", "kempe", "swap", "shift"), z_align=True),
    Option2Condition("sep_ov2d_w10_noshift", mode="sep_ov2d", weight=1.0, sep_target=2, moves=("move", "kempe", "swap"), z_align=True),
    Option2Condition("sep_prox03_w05", mode="sep_prox03", weight=0.5, sep_target=3, moves=("move", "kempe", "swap", "shift"), z_align=True),
    Option2Condition("proj35_w05", mode="proj35_fp", weight=0.5, moves=("move", "kempe", "swap", "shift"), z_align=False),
    Option2Condition("proj35_w10", mode="proj35_fp", weight=1.0, moves=("move", "kempe", "swap", "shift"), z_align=False),
    Option2Condition("proj35_w20", mode="proj35_fp", weight=2.0, moves=("move", "kempe", "swap", "shift"), z_align=False),
    Option2Condition("proj35_w10_noshift", mode="proj35_fp", weight=1.0, moves=("move", "kempe", "swap"), z_align=False),
    Option2Condition("proj35_4dir_w05", mode="proj35_4dir_fp", weight=0.5, moves=("move", "kempe", "swap", "shift"), z_align=True),
    Option2Condition("proj35_4dir_w10", mode="proj35_4dir_fp", weight=1.0, moves=("move", "kempe", "swap", "shift"), z_align=True),
)


def _oblique_table_for_azimuth(faces: list, a_idx: np.ndarray, b_idx: np.ndarray, nonshare: np.ndarray, cap: int, azimuth: float) -> np.ndarray:
    """Compute boolean conflict table [n_pairs, 2*cap-1] for one azimuth at 35-deg elevation."""
    if len(faces) < 2 or not np.any(nonshare):
        return np.zeros((len(a_idx), 2 * cap - 1), dtype=bool)
    yaw, pitch = math.radians(azimuth), math.radians(35.0)
    z_step_norm = math.cos(pitch) / 100.0
    a, b = -math.sin(yaw), math.cos(yaw)
    d, e = -math.cos(yaw) * math.sin(pitch), -math.sin(yaw) * math.sin(pitch)
    base_polys = [affine_transform(poly, [a, b, d, e, 0.0, 0.0]) for _, poly in faces]
    bounds = np.array([p.bounds for p in base_polys])
    u_min, v_min, u_max, v_max = bounds[:, 0], bounds[:, 1], bounds[:, 2], bounds[:, 3]
    max_shift = max(0, cap - 1) * z_step_norm
    uv_ov = (
        (u_min[a_idx] <= u_max[b_idx])
        & (u_min[b_idx] <= u_max[a_idx])
        & (v_min[a_idx] <= v_max[b_idx] + max_shift)
        & (v_min[b_idx] <= v_max[a_idx] + max_shift)
        & nonshare
    )
    cand = np.flatnonzero(uv_ov)
    table = np.zeros((len(a_idx), 2 * cap - 1), dtype=bool)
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
            table[sub, dz + (cap - 1)] = shapely.area(inter) > PROJ_AREA_EPS
    return table


def precompute_dataset_penalties(geom, proj_ctx: dict, cap: int, include_4dir: bool = True) -> dict:
    """Precompute non-sharing separation pairs and exact 35-deg delta-z conflict tables once per dataset."""
    faces = proj_ctx["faces"]
    a_idx, b_idx, truth = proj_ctx["a_idx"], proj_ctx["b_idx"], proj_ctx["truth"]
    face_eids = np.array([eid for eid, _ in faces], dtype=np.int64)
    nonshare = ~truth

    polys = np.asarray([p for _, p in faces], dtype=object)
    if np.any(nonshare):
        dists = shapely.distance(polys[a_idx[nonshare]], polys[b_idx[nonshare]])
        ns_a = face_eids[a_idx[nonshare]]
        ns_b = face_eids[b_idx[nonshare]]
        ov2d_mask = dists == 0.0
        prox03_mask = dists <= 0.03
        sep_ov2d = (ns_a[ov2d_mask], ns_b[ov2d_mask])
        sep_prox03 = (ns_a[prox03_mask], ns_b[prox03_mask])
    else:
        empty = np.empty(0, dtype=np.int64)
        sep_ov2d = (empty, empty)
        sep_prox03 = (empty, empty)

    # Precompute 35-deg oblique conflict table for non-sharing face pairs (az=45 deg)
    t45 = _oblique_table_for_azimuth(faces, a_idx, b_idx, nonshare, cap, AZIMUTH)
    keep1 = t45.any(axis=1)
    proj_a = face_eids[a_idx[keep1]]
    proj_b = face_eids[b_idx[keep1]]
    proj_table = t45[keep1]

    if include_4dir:
        # Exact 180-deg reflection symmetry: t(225)[dz] == t(45)[-dz], t(315)[dz] == t(135)[-dz].
        t135 = _oblique_table_for_azimuth(faces, a_idx, b_idx, nonshare, cap, 135.0)
        counts4 = (
            t45.astype(np.int64)
            + t45[:, ::-1].astype(np.int64)
            + t135.astype(np.int64)
            + t135[:, ::-1].astype(np.int64)
        )
        keep4 = counts4.any(axis=1)
        proj4_a = face_eids[a_idx[keep4]]
        proj4_b = face_eids[b_idx[keep4]]
        proj4_table = counts4[keep4]
    else:
        proj4_a = np.empty(0, dtype=np.int64)
        proj4_b = np.empty(0, dtype=np.int64)
        proj4_table = np.zeros((0, 2 * cap - 1), dtype=np.int64)

    return {
        "cap": cap,
        "sep_ov2d": sep_ov2d,
        "sep_prox03": sep_prox03,
        "proj_a": proj_a,
        "proj_b": proj_b,
        "proj_table": proj_table,
        "proj4_a": proj4_a,
        "proj4_b": proj4_b,
        "proj4_table": proj4_table,
        "proj_offset": cap - 1,
    }


def projected_fp_by_azimuth(
    proj_ctx: dict,
    levels: tuple[int, ...] | list[int],
    azimuths: tuple[float, ...] = (45.0, 135.0, 225.0, 315.0),
    elevation: float = 35.0,
) -> dict[int, int]:
    """Compute exact non-sharing projected false-crossing counts across multiple camera azimuths."""
    faces = proj_ctx["faces"]
    n_faces = len(faces)
    if n_faces < 2:
        return {int(az): 0 for az in azimuths}
    pitch = math.radians(elevation)
    z_step_norm = 0.0 if elevation == 90 else math.cos(pitch) / 100.0
    bottom = min(levels)
    out: dict[int, int] = {}
    for az in azimuths:
        yaw = math.radians(az)
        a, b = -math.sin(yaw), math.cos(yaw)
        d, e = -math.cos(yaw) * math.sin(pitch), -math.sin(yaw) * math.sin(pitch)
        shapes = np.asarray(
            [affine_transform(poly, [a, b, d, e, 0.0, (levels[idx] - bottom) * z_step_norm]) for idx, poly in faces],
            dtype=object,
        )
        overlap = np.zeros((n_faces, n_faces), dtype=bool)
        left, right = STRtree(shapes).query(shapes, predicate="intersects")
        keep = left < right
        left, right = left[keep], right[keep]
        if len(left):
            inter = shapely.intersection(shapes[left], shapes[right])
            overlap[left, right] = shapely.area(inter) > PROJ_AREA_EPS
        hit = overlap[proj_ctx["a_idx"], proj_ctx["b_idx"]]
        out[int(az)] = int(np.count_nonzero(hit & (~proj_ctx["truth"])))
    return out


class ProjectionAwareObjective(Objective):
    """Prototype extension of solve_layers_compact.Objective with extra penalty terms."""

    supports_shift_cache = False

    def __init__(self, problem, config: Config, cond: Option2Condition, precomp: dict):
        super().__init__(problem, config)
        self.cond = cond
        self.mode = cond.mode
        self.extra_weight = float(cond.weight)
        self.sep_target = int(cond.sep_target)
        self.sep_a = np.empty(0, dtype=np.int64)
        self.sep_b = np.empty(0, dtype=np.int64)
        self.proj_a = np.empty(0, dtype=np.int64)
        self.proj_b = np.empty(0, dtype=np.int64)
        self.proj_table = None
        self.proj_offset = int(precomp["proj_offset"])
        self.edge_sep_nbrs: list[np.ndarray] = [np.empty(0, dtype=np.int64) for _ in range(problem.n)]
        self.edge_proj_pos: list[list[tuple[int, int, bool]]] = [[] for _ in range(problem.n)]

        if self.mode in ("sep_ov2d", "sep_prox03"):
            self.sep_a, self.sep_b = precomp[self.mode]
            nbr_lists: list[list[int]] = [[] for _ in range(problem.n)]
            for ea, eb in zip(self.sep_a, self.sep_b):
                nbr_lists[int(ea)].append(int(eb))
                nbr_lists[int(eb)].append(int(ea))
            self.edge_sep_nbrs = [np.array(lst, dtype=np.int64) for lst in nbr_lists]
        elif self.mode == "proj35_fp":
            self.proj_a = precomp["proj_a"]
            self.proj_b = precomp["proj_b"]
            self.proj_table = precomp["proj_table"]
            self.proj_rows = np.arange(len(self.proj_a), dtype=np.int64)
            for row, (ea, eb) in enumerate(zip(self.proj_a, self.proj_b)):
                self.edge_proj_pos[int(ea)].append((int(eb), row, True))
                self.edge_proj_pos[int(eb)].append((int(ea), row, False))
        elif self.mode == "proj35_4dir_fp":
            self.proj_a = precomp["proj4_a"]
            self.proj_b = precomp["proj4_b"]
            self.proj_table = precomp["proj4_table"]
            self.proj_rows = np.arange(len(self.proj_a), dtype=np.int64)
            for row, (ea, eb) in enumerate(zip(self.proj_a, self.proj_b)):
                self.edge_proj_pos[int(ea)].append((int(eb), row, True))
                self.edge_proj_pos[int(eb)].append((int(ea), row, False))
        elif self.mode != "none":
            raise ValueError(f"Unknown Option2 mode: {self.mode!r}")

    def extra_penalty(self, layers: np.ndarray) -> float:
        if not self.extra_weight:
            return 0.0
        if self.mode in ("sep_ov2d", "sep_prox03") and len(self.sep_a):
            diffs = np.abs(layers[self.sep_a] - layers[self.sep_b])
            return self.extra_weight * float(np.maximum(0, self.sep_target - diffs).sum())
        if self.mode == "proj35_fp" and len(self.proj_a):
            dz = layers[self.proj_a] - layers[self.proj_b] + self.proj_offset
            return self.extra_weight * float(np.count_nonzero(self.proj_table[self.proj_rows, dz]))
        if self.mode == "proj35_4dir_fp" and len(self.proj_a):
            dz = layers[self.proj_a] - layers[self.proj_b] + self.proj_offset
            return self.extra_weight * 0.25 * float(self.proj_table[self.proj_rows, dz].sum())
        return 0.0

    def value(self, layers: np.ndarray) -> float:
        return super().value(layers) + self.extra_penalty(layers)

    def coordinate_deltas(self, layers: np.ndarray, edge: int, targets: np.ndarray) -> np.ndarray:
        deltas = super().coordinate_deltas(layers, edge, targets)
        if not self.extra_weight:
            return deltas
        old = int(layers[edge])
        if self.mode in ("sep_ov2d", "sep_prox03") and len(self.edge_sep_nbrs[edge]):
            nb_layers = layers[self.edge_sep_nbrs[edge]]
            old_p = float(np.maximum(0, self.sep_target - np.abs(old - nb_layers)).sum())
            new_p = np.maximum(0, self.sep_target - np.abs(targets[:, None] - nb_layers[None, :])).sum(axis=1)
            deltas += self.extra_weight * (new_p - old_p)
        elif self.mode == "proj35_fp" and self.edge_proj_pos[edge]:
            for other, row, is_left in self.edge_proj_pos[edge]:
                ol = int(layers[other])
                old_dz = (old - ol if is_left else ol - old) + self.proj_offset
                old_hit = 1 if self.proj_table[row, old_dz] else 0
                new_dz = (targets - ol if is_left else ol - targets) + self.proj_offset
                new_hit = self.proj_table[row, new_dz].astype(np.int64)
                deltas += self.extra_weight * (new_hit - old_hit)
        elif self.mode == "proj35_4dir_fp" and self.edge_proj_pos[edge]:
            scale = 0.25 * self.extra_weight
            for other, row, is_left in self.edge_proj_pos[edge]:
                ol = int(layers[other])
                old_dz = (old - ol if is_left else ol - old) + self.proj_offset
                old_cnt = int(self.proj_table[row, old_dz])
                new_dz = (targets - ol if is_left else ol - targets) + self.proj_offset
                new_cnt = self.proj_table[row, new_dz].astype(np.int64)
                deltas += scale * (new_cnt - old_cnt)
        return deltas

    def component_shift_deltas(self, layers: np.ndarray, record: dict, targets: np.ndarray, total_layer_sum: int) -> np.ndarray:
        deltas = super().component_shift_deltas(layers, record, targets, total_layer_sum)
        if not self.extra_weight:
            return deltas
        comp = record["comp"]
        base_p = self.extra_penalty(layers)
        cand = layers.copy()
        for idx, t in enumerate(targets):
            cand[comp] = t
            deltas[idx] += self.extra_penalty(cand) - base_p
        return deltas

    def metrics(self, layers: np.ndarray) -> dict:
        m = super().metrics(layers)
        m["extra_penalty"] = self.extra_penalty(layers)
        return m

    def reported_value(self, metrics: dict) -> float:
        return super().reported_value(metrics) + metrics.get("extra_penalty", 0.0)


def solve_option2_case(
    geom,
    prob,
    precomp: dict,
    cond: Option2Condition,
    seed: int,
    max_iterations: int,
    time_budget: float,
) -> tuple[dict, dict, dict]:
    """Run one Option 2 case and return (layout_payload, report_payload, summary_meta)."""
    started_at = perf_counter()
    deadline = started_at + time_budget if time_budget else None
    cfg = Config(
        method="anneal",
        objective="hybrid",
        alpha=cond.alpha,
        gamma=cond.gamma,
        seed=seed,
        reg=REG,
        max_iterations=max_iterations,
        time_budget=time_budget,
        moves=cond.moves,
        z_align=cond.z_align,
    )
    obj = ProjectionAwareObjective(prob, cfg, cond, precomp)
    initial = initial_coloring(prob, "anneal")
    cap = int(initial.max()) + 1
    if cap != precomp["cap"]:
        raise RuntimeError(f"Initial DSatur cap {cap} != precomputed {precomp['cap']}")
    preprocessing_seconds = perf_counter() - started_at
    rng = random.Random(seed)
    layers, stage = search_stage(obj, initial, cap, max_iterations, 0, rng, started_at, deadline)

    z_inverted = False
    if cfg.should_z_align(stage["iterations"]):
        aligned, z_inverted = align_layers_z(prob, layers, face_areas=obj.face_areas)
        if z_inverted:
            check_layout(prob, aligned, cap)
            aligned_metrics = obj.metrics(aligned)
            aligned_value = obj.reported_value(aligned_metrics)
            if not math.isclose(aligned_value, stage["optimized_value"], rel_tol=1e-10, abs_tol=1e-8):
                raise RuntimeError("Z-inversion changed the Option 2 objective value.")
            layers = aligned
            stage["layers"] = aligned.tolist()
            stage["metrics"] = aligned_metrics
            stage["optimized_value"] = aligned_value

    elapsed = perf_counter() - started_at
    layout = {
        "nodes": prob.data["nodes"],
        "hyperedges": [
            {**edge, "layer": int(layer)}
            for edge, layer in zip(prob.data["hyperedges"], stage["layers"], strict=True)
        ],
        "overlaps": prob.overlaps,
    }
    report = {
        "backend": "python_prototype",
        "condition": asdict(cond),
        "input_sha256": geom.hashes["input_sha256"],
        "problem_signature": prob.signature,
        "seed": seed,
        "max_iterations": max_iterations,
        "iterations": stage["iterations"],
        "termination_reason": stage["termination_reason"],
        "z_inverted": z_inverted,
        "preprocessing_seconds": preprocessing_seconds,
        "elapsed_seconds": elapsed,
        "optimized_value": stage["optimized_value"],
        "metrics": stage["metrics"],
        "stages": [stage],
    }
    return layout, report, {
        "iterations": stage["iterations"],
        "termination_reason": stage["termination_reason"],
        "solver_elapsed_seconds": elapsed,
        "preprocessing_seconds": preprocessing_seconds,
        "z_inverted": z_inverted,
        "optimized_value": stage["optimized_value"],
        "extra_penalty": stage["metrics"]["extra_penalty"],
    }


def run_option2(
    output_dir: Path,
    datasets: tuple[str, ...] = OPTION2_DATASETS,
    conditions: tuple[Option2Condition, ...] = OPTION2_CONDITIONS,
    seeds: tuple[int, ...] = (0, 1, 2, 3, 4),
    max_iterations: int = 20_000,
    case_budget: float = 45.0,
    total_budget: float = 900.0,
) -> dict:
    """Run all Option 2 benchmark cases sequentially with independent STRtree verification."""
    output_dir.mkdir(parents=True, exist_ok=True)
    started = monotonic()
    deadline = started + total_budget
    rows: list[dict] = []

    need_4dir = any(c.mode == "proj35_4dir_fp" for c in conditions)
    for dataset_name in datasets:
        _, source_path = DATASETS[dataset_name]
        geom = make_geometry(source_path, REG)
        proj_ctx = prepare_projection_context(geom)
        prob = prepare_problem(geom.data, reg=REG)
        init = initial_coloring(prob, "anneal")
        cap = int(init.max()) + 1
        precomp = precompute_dataset_penalties(geom, proj_ctx, cap, include_4dir=need_4dir)

        for cond in conditions:
            for seed in seeds:
                if monotonic() >= deadline:
                    break
                tag = f"seed-{seed}"
                case_dir = output_dir / "cases" / dataset_name / cond.name / tag
                case_dir.mkdir(parents=True, exist_ok=True)
                t0 = monotonic()
                remaining = max(1.0, deadline - t0)
                budget = min(case_budget, remaining)

                layout, report, meta = solve_option2_case(
                    geom, prob, precomp, cond, seed, max_iterations, budget,
                )
                save_json(case_dir / "layout.json", layout)
                save_json(case_dir / "report.json", report)

                # Independent STRtree verification on saved layout
                saved_layout = read_json(case_dir / "layout.json")
                levels, verified_metrics = read_layout_metrics(
                    saved_layout, geom, f"option2/{dataset_name}/{cond.name}/{tag}", continuous=False,
                )
                indep = independent_penetration_and_spans(geom.data, levels)
                verified_metrics["pillar_penetration_count"] = indep["pillar_penetration_count"]
                verified_metrics["worst_vertex_span"] = indep["worst_vertex_span"]

                # Cross-check report metrics vs independent metrics
                rep_m = report["metrics"]
                check_report_metrics(rep_m, verified_metrics, f"option2/{dataset_name}/{cond.name}/{tag}", check_spans=True)
                for key in ("used_layer_count", "pillar_length", "pillar_penetration_count", "overlap_violation_count"):
                    if rep_m[key] != verified_metrics[key]:
                        raise ValueError(f"Metric mismatch for {key}: {rep_m[key]} != {verified_metrics[key]}")
                if not close(rep_m["l2_scaled_qp"], verified_metrics["l2_scaled_qp"]):
                    raise ValueError("l2_scaled_qp mismatch between solver report and independent verifier")
                if verified_metrics["overlap_violation_count"] != 0:
                    raise ValueError(f"Overlap violation count != 0: {verified_metrics['overlap_violation_count']}")

                projs = compute_all_projections(geom, proj_ctx, levels, (35, 75))
                p35, p75 = projs["35"], projs["75"]
                az_fps = projected_fp_by_azimuth(proj_ctx, levels)
                if az_fps[45] != p35["projected_crossing_fp"]:
                    raise ValueError(f"45-deg FP mismatch: {az_fps[45]} != {p35['projected_crossing_fp']}")
                mean_4dir_fp = (az_fps[45] + az_fps[135] + az_fps[225] + az_fps[315]) / 4.0
                wall = monotonic() - t0
                record = {
                    "dataset": dataset_name,
                    "condition": cond.name,
                    "mode": cond.mode,
                    "weight": cond.weight,
                    "has_shift": "shift" in cond.moves,
                    "z_align": cond.z_align,
                    "seed": seed,
                    "status": "verified",
                    "K": verified_metrics["used_layer_count"],
                    "B": verified_metrics["pillar_length"],
                    "F_scaled": verified_metrics["l2_scaled_qp"],
                    "P_z": verified_metrics["pillar_penetration_count"],
                    "top5_hub_mean_span": verified_metrics["top5_constrained_hub_mean_span"],
                    "worst_vertex_span": verified_metrics["worst_vertex_span"],
                    "overlap_violation_count": verified_metrics["overlap_violation_count"],
                    "extra_penalty": meta["extra_penalty"],
                    "optimized_value": meta["optimized_value"],
                    "z_inverted": meta["z_inverted"],
                    "iterations": meta["iterations"],
                    "termination_reason": meta["termination_reason"],
                    "wall_seconds": wall,
                    "solver_elapsed_seconds": meta["solver_elapsed_seconds"],
                    "proj35_overdraw_px": p35["overdraw_pixel_count"],
                    "proj35_overdraw_samples": p35["overdraw_sample_count"],
                    "proj35_crossing_pairs": p35["projected_crossing_pairs"],
                    "proj35_crossing_tp": p35["projected_crossing_tp"],
                    "proj35_crossing_fp": p35["projected_crossing_fp"],
                    "proj35_pillar_px": p35["projected_pillar_length_px"],
                    "proj35_az45_fp": az_fps[45],
                    "proj35_az135_fp": az_fps[135],
                    "proj35_az225_fp": az_fps[225],
                    "proj35_az315_fp": az_fps[315],
                    "proj35_4dir_mean_fp": mean_4dir_fp,
                    "proj75_overdraw_px": p75["overdraw_pixel_count"],
                    "proj75_crossing_pairs": p75["projected_crossing_pairs"],
                    "proj75_crossing_fp": p75["projected_crossing_fp"],
                    "proj75_pillar_px": p75["projected_pillar_length_px"],
                    "case_dir": root_relative(case_dir),
                }
                save_json(case_dir / "case.json", record)
                rows.append(record)
                print(
                    f"[opt2 {dataset_name}/{cond.name}/seed-{seed}] K={record['K']} B={record['B']} "
                    f"P={record['P_z']} 35(ov={record['proj35_overdraw_px']}, fp45={record['proj35_crossing_fp']}, "
                    f"fp4dir={record['proj35_4dir_mean_fp']:.1f}) {wall:.2f}s",
                    flush=True,
                )

    # Aggregate medians per (dataset, condition)
    agg_keys = (
        "K",
        "B",
        "F_scaled",
        "P_z",
        "top5_hub_mean_span",
        "worst_vertex_span",
        "extra_penalty",
        "proj35_overdraw_px",
        "proj35_crossing_pairs",
        "proj35_crossing_fp",
        "proj35_pillar_px",
        "proj35_az45_fp",
        "proj35_az135_fp",
        "proj35_az225_fp",
        "proj35_az315_fp",
        "proj35_4dir_mean_fp",
        "proj75_overdraw_px",
        "proj75_crossing_pairs",
        "proj75_crossing_fp",
        "solver_elapsed_seconds",
    )
    aggregated: list[dict] = []
    for dataset_name in datasets:
        for cond in conditions:
            grp = [r for r in rows if r["dataset"] == dataset_name and r["condition"] == cond.name]
            if not grp:
                continue
            entry = {
                "dataset": dataset_name,
                "condition": cond.name,
                "mode": cond.mode,
                "weight": cond.weight,
                "has_shift": "shift" in cond.moves,
                "z_align": cond.z_align,
                "n_seeds": len(grp),
            }
            for k in agg_keys:
                vals = [r[k] for r in grp if r.get(k) is not None]
                if vals:
                    entry[k] = {
                        "median": float(median(vals)),
                        "min": float(min(vals)),
                        "max": float(max(vals)),
                    }
            aggregated.append(entry)

    if rows:
        csv_path = output_dir / "option2_results.csv"
        fieldnames = list(rows[0].keys())
        with csv_path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(rows)

    return {
        "rows": rows,
        "aggregated": aggregated,
        "elapsed_seconds": monotonic() - started,
    }
