#!/usr/bin/env python3
"""Exp B1 runner for visnotes_fixed_height_gap_01 (closed-loop Z re-optimization at fixed K & H_box).

Targets selected 3 datasets from visnotes_goldilocks_bench_01 (seed0, commit db66102b):
  1. marseille_fixed   : proposed_free (K=8) & proposed_anchored_025 (K=11), H_ref & H_greedy
  2. dblp_tpami_2020   : proposed_free (K=30), H_ref & H_greedy
  3. dblp_tvcg_2013_2020: proposed_free (K=41), H_greedy (required)

Does NOT modify solve_layers_compact.py or native/. Instead subclasses Objective as
ScaledPillarObjective so the integer pillar term B_idx is multiplied by s = delta_eff / delta_ref
(aligning with B_phys = s * B_idx), rebuilds canopy and window-crossing tables at delta_eff(K),
and runs a strict fixed-K simulated annealer (empty layers forbidden, used_layers == K verified
on every candidate and final state) with z_budget_final=8000 and single-threaded BLAS.
"""

from __future__ import annotations

import os

THREAD_LIMITS = {
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "BLIS_NUM_THREADS": "1",
    "NUMEXPR_NUM_THREADS": "1",
}
os.environ.update(THREAD_LIMITS)

import argparse
import csv
from datetime import datetime, timezone
from hashlib import sha256
import json
import math
from pathlib import Path
import platform
import random
import subprocess
import sys
import time
from typing import Any, Sequence

import numpy as np
import scipy
import shapely

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.visnotes_fixed_height_gap_01.fixed_height_core import (
    BENCH_COMMIT,
    BENCH_DIR,
    DEFAULT_ALPHA_MAX,
    DEFAULT_ALPHA_MIN,
    audit_invariant_4_prime,
    build_layout_context,
    compute_congestion_at_delta_eff,
    compute_height_references,
    compute_s_factor,
    evaluate_gap_layout_metrics,
    solve_normalized_water_filling,
)
from experiments.visnotes_readability_metrics import (
    DEFAULT_W_VIS,
    compute_window_crossing_table,
    inject_crossing_table_into_objective,
)
from experiments.visnotes_visibility import extract_layers
from native.compact_search import DEFAULT_LIBRARY as DEFAULT_SEARCH_LIBRARY
from solve_layers_compact import (
    Config,
    GUIDED_MOVES,
    IMPROVEMENT_TOLERANCE,
    MOVES,
    Objective,
    _pick_active_guided_op_py,
    _propose_guided_py,
    _refresh_python_hotspots,
    extract_overlaps_strtree,
    insertion_permutation,
    pick_weighted_move,
    propose,
)
from solve_layers_tree import prepare_problem

EXPERIMENT_ID = "visnotes_fixed_height_gap_01"
DEFAULT_OUT_DIR = ROOT / "results" / "experiments" / EXPERIMENT_ID

# Default selected Exp B1 cases: (dataset, method, ref_kind)
DEFAULT_B1_CASES: tuple[tuple[str, str, str], ...] = (
    ("marseille_fixed", "proposed_free", "H_ref"),
    ("marseille_fixed", "proposed_free", "H_greedy"),
    ("marseille_fixed", "proposed_anchored_025", "H_ref"),
    ("marseille_fixed", "proposed_anchored_025", "H_greedy"),
    ("dblp_tpami_2020", "proposed_free", "H_ref"),
    ("dblp_tpami_2020", "proposed_free", "H_greedy"),
    ("dblp_tvcg_2013_2020", "proposed_free", "H_greedy"),
)

B1_CSV_COLUMNS: tuple[str, ...] = (
    "dataset",
    "method",
    "ref_kind",
    "variant",
    "seed",
    "k_ref",
    "fixed_k",
    "used_layers",
    "empty_layer_count",
    "delta_ref",
    "expected_total_height_phys",
    "s_factor",
    "delta_eff",
    "budget",
    "obj_js_posthoc",
    "obj_js_reopt",
    "delta_obj_js",
    "mvar_35_posthoc_unif",
    "mvar_35_reopt_unif",
    "delta_mvar_35_unif",
    "mvar_35_posthoc_wf",
    "mvar_35_reopt_wf",
    "delta_mvar_35_wf",
    "mvar_18_posthoc_wf",
    "mvar_18_reopt_wf",
    "delta_mvar_18_wf",
    "cvr80_35_posthoc_wf",
    "cvr80_35_reopt_wf",
    "delta_cvr80_35_wf",
    "sop50_35_posthoc_wf",
    "sop50_35_reopt_wf",
    "delta_sop50_35_wf",
    "mvar_band_5dv_posthoc_wf",
    "mvar_band_5dv_reopt_wf",
    "mvar_band_020h_posthoc_wf",
    "mvar_band_020h_reopt_wf",
    "x25d_posthoc_wf",
    "x25d_reopt_wf",
    "b_int_posthoc",
    "b_int_reopt",
    "delta_b_int",
    "b_phys_posthoc_wf",
    "b_phys_reopt_wf",
    "delta_b_phys_wf",
    "ink_ratio_posthoc_wf",
    "ink_ratio_reopt_wf",
    "pz_posthoc",
    "pz_reopt",
    "delta_pz",
    "gap_ratio_reopt_wf",
    "kkt_u_max_reopt_wf",
    "kkt_dh_max_reopt_wf",
    "overlap_violations_reopt",
    "empty_layer_rejects",
    "invariant_4p_passed",
    "elapsed_seconds",
    "layout_json_path",
)


class ScaledPillarObjective(Objective):
    """Objective subclass multiplying the integer pillar term B_idx by pillar_scale = s.

    Aligns the SA objective with physical pillar length B_phys = s * B_idx (up to the
    constant factor delta_ref), while keeping alpha*Q, gamma*P, lambda_canopy*Omega_asym(delta_eff),
    and lambda_xing*Xi_w(delta_eff) on their exact configured weights.
    """

    def __init__(
        self,
        problem,
        config: Config,
        *,
        pillar_scale: float = 1.0,
        proj_cap: int | None = None,
        canopy_cap: int | None = None,
        native_library: Path | None = None,
    ):
        s = float(pillar_scale)
        if not math.isfinite(s) or s <= 0.0:
            raise ValueError(f"pillar_scale must be finite and strictly positive, got {pillar_scale!r}.")
        self.pillar_scale = s
        super().__init__(
            problem,
            config,
            proj_cap=proj_cap,
            canopy_cap=canopy_cap,
            native_library=native_library,
        )

    def value(self, layers):
        value = 0.0
        bounds = None
        if self.use_pillars or (self.config.gamma and len(self.pen_nonmember_edges)):
            bounds = self.shared_bounds(layers)
        if self.use_pillars:
            spans = bounds[1] - bounds[0]
            value = self.pillar_scale * float(spans.sum())
            if self.degree_factor:
                value += self.degree_factor * float(np.dot(self.shared_degrees, spans * spans))
        if self.quadratic_factor:
            differences = layers[self.left] - layers[self.right]
            energy = float(np.dot(self.pair_weights, differences * differences))
            if self.config.reg:
                total = int(layers.sum())
                squared_gaps = self.problem.n * int(np.dot(layers, layers)) - total * total
                energy += self.config.reg * squared_gaps
            value += self.quadratic_factor * energy
        if self.config.gamma and len(self.pen_nonmember_edges):
            value += self.config.gamma * self.active_penetration_count(layers, bounds)
        if self.proj_weight > 0.0 and len(self.proj_a):
            value += self.proj_penalty(layers)
        if self.canopy_weight > 0.0:
            value += self.canopy_penalty(layers)
        return value

    def coordinate_deltas(self, layers, edge, targets):
        deltas = super().coordinate_deltas(layers, edge, targets)
        if self.use_pillars and self.pillar_scale != 1.0:
            old = int(layers[edge])
            p_diff = np.zeros(len(targets), dtype=np.float64)
            for others in self.coordinate_groups[edge]:
                levels = layers[others]
                low, high = int(levels.min()), int(levels.max())
                spans = np.maximum(high, targets) - np.minimum(low, targets)
                old_span = max(high, old) - min(low, old)
                p_diff += spans - old_span
            deltas += (self.pillar_scale - 1.0) * p_diff
        return deltas

    def component_shift_deltas(self, layers, record, targets, total_layer_sum):
        deltas = super().component_shift_deltas(layers, record, targets, total_layer_sum)
        if self.use_pillars and self.pillar_scale != 1.0:
            p_diff = np.zeros(len(targets), dtype=np.float64)
            for comp_in, ext, _ in record["shared_groups"]:
                comp_levels = layers[comp_in]
                if len(ext):
                    ext_levels = layers[ext]
                    ext_low, ext_high = int(ext_levels.min()), int(ext_levels.max())
                    old_low = min(ext_low, int(comp_levels.min()))
                    old_high = max(ext_high, int(comp_levels.max()))
                    new_spans = np.maximum(ext_high, targets) - np.minimum(ext_low, targets)
                else:
                    old_low, old_high = int(comp_levels.min()), int(comp_levels.max())
                    new_spans = np.zeros(len(targets), dtype=np.int64)
                p_diff += new_spans - (old_high - old_low)
            deltas += (self.pillar_scale - 1.0) * p_diff
        return deltas

    def reported_value(self, metrics):
        scaled_pillar = self.pillar_scale * float(metrics["pillar_length"])
        quadratic = metrics["l2_scaled_qp"]
        values = {
            "pillar": scaled_pillar,
            "squared": quadratic,
            "hybrid": scaled_pillar + self.config.alpha * quadratic,
            "degree-span": scaled_pillar + self.config.beta * metrics["degree_span_square_sum"],
        }
        pen_count = (
            metrics["strict_interior_penetration_count"]
            if self.penetration_mode == "strict"
            else metrics["pillar_penetration_count"]
        )
        return (
            values[self.config.objective]
            + self.config.gamma * pen_count
            + metrics.get("proj35_penalty", 0.0)
            + metrics.get("canopy_penalty", 0.0)
        )


def _sha256_file(path: Path) -> str:
    h = sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _atomic_write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, path)


def _atomic_write_csv(path: Path, columns: tuple[str, ...], rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with tmp.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(columns), extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
    os.replace(tmp, path)


def _git_info() -> dict[str, Any]:
    try:
        commit = subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=str(ROOT), text=True, stderr=subprocess.DEVNULL
        ).strip()
        branch = subprocess.check_output(
            ["git", "rev-parse", "--abbrev-ref", "HEAD"], cwd=str(ROOT), text=True, stderr=subprocess.DEVNULL
        ).strip()
        status = subprocess.check_output(
            ["git", "status", "--short"], cwd=str(ROOT), text=True, stderr=subprocess.DEVNULL
        ).splitlines()
        dirty = [ln for ln in status if ln.strip()]
        return {"git_commit": commit, "git_branch": branch, "git_dirty": bool(dirty), "git_dirty_files": dirty}
    except Exception as exc:  # pragma: no cover
        return {"git_commit": "unknown", "git_branch": "unknown", "git_dirty": None, "git_dirty_files": [str(exc)]}


def _check_full_k_candidate(
    current: np.ndarray,
    candidate: np.ndarray,
    counts: np.ndarray,
    cap: int,
) -> tuple[bool, np.ndarray | None]:
    """Return (is_full_k, new_counts) verifying zero empty layers across 0..cap-1."""
    diff_idx = np.flatnonzero(candidate != current)
    if len(diff_idx) == 0:
        return False, None
    new_counts = counts.copy()
    for idx in diff_idx.tolist():
        old_l = int(current[idx])
        new_l = int(candidate[idx])
        new_counts[old_l] -= 1
        new_counts[new_l] += 1
    if len(new_counts) != cap or int(np.min(new_counts)) < 1:
        return False, None
    return True, new_counts


class _EdgeDeltaEvaluator:
    """Exact O(deg) single-edge delta evaluator for ScaledPillarObjective (all edges)."""

    def __init__(self, objective: ScaledPillarObjective):
        self.obj = objective
        n = objective.problem.n
        # Build all-edge groups & penetration updates (unlike Objective.coordinate_groups
        # which excludes constrained edges).
        inc_groups: list[list[np.ndarray]] = [[] for _ in range(n)]
        for node_idx in objective.shared_vertices.tolist():
            grp = objective.incident[node_idx]
            for e in grp:
                inc_groups[e].append(np.array([m for m in grp if m != e], dtype=np.int64))
        self.inc_groups = inc_groups

        pen_inc: list[list[tuple[np.ndarray, np.ndarray]]] = [[] for _ in range(n)]
        pen_nm: list[list[np.ndarray]] = [[] for _ in range(n)]
        for inc_tuple, nm_tuple in zip(objective.pen_inc_lists, objective.pen_nm_lists, strict=True):
            nm_arr = np.array(nm_tuple, dtype=np.int64)
            inc_arr = np.array(inc_tuple, dtype=np.int64)
            for e in inc_tuple:
                pen_inc[e].append((np.array([m for m in inc_tuple if m != e], dtype=np.int64), nm_arr))
            for e in nm_tuple:
                pen_nm[e].append(inc_arr)
        self.pen_inc = pen_inc
        self.pen_nm = pen_nm

    def delta_single(self, layers: np.ndarray, edge: int, target: int) -> float:
        old = int(layers[edge])
        tgt = int(target)
        if old == tgt:
            return 0.0
        obj = self.obj
        dv = 0.0
        if obj.use_pillars:
            p_diff = 0
            for others in self.inc_groups[edge]:
                levels = layers[others]
                lo = int(levels.min())
                hi = int(levels.max())
                old_span = (hi if hi > old else old) - (lo if lo < old else old)
                new_span = (hi if hi > tgt else tgt) - (lo if lo < tgt else tgt)
                p_diff += new_span - old_span
            dv += obj.pillar_scale * float(p_diff)
        if obj.quadratic_factor:
            row_w = obj.problem.regularized[edge]
            dv += obj.quadratic_factor * (tgt - old) * (
                (tgt + old) * obj.problem.row_sums[edge] - 2.0 * float(np.dot(row_w, layers))
            )
        if obj.config.gamma:
            gamma = obj.config.gamma
            strict = obj.penetration_mode == "strict"
            for others, nm_arr in self.pen_inc[edge]:
                lv = layers[others]
                ol, oh = int(lv.min()), int(lv.max())
                nf = layers[nm_arr]
                old_lo, old_hi = (ol if ol < old else old), (oh if oh > old else old)
                new_lo, new_hi = (ol if ol < tgt else tgt), (oh if oh > tgt else tgt)
                if old_lo < old_hi:
                    old_cnt = int(
                        np.count_nonzero((nf > old_lo) & (nf < old_hi))
                        if strict
                        else np.count_nonzero((nf >= old_lo) & (nf <= old_hi))
                    )
                else:
                    old_cnt = 0
                if new_lo < new_hi:
                    new_cnt = int(
                        np.count_nonzero((nf > new_lo) & (nf < new_hi))
                        if strict
                        else np.count_nonzero((nf >= new_lo) & (nf <= new_hi))
                    )
                else:
                    new_cnt = 0
                dv += gamma * float(new_cnt - old_cnt)
            for inc_arr in self.pen_nm[edge]:
                ilv = layers[inc_arr]
                vl, vh = int(ilv.min()), int(ilv.max())
                if vl < vh:
                    if strict:
                        was_in = 1 if vl < old < vh else 0
                        now_in = 1 if vl < tgt < vh else 0
                    else:
                        was_in = 1 if vl <= old <= vh else 0
                        now_in = 1 if vl <= tgt <= vh else 0
                    dv += gamma * float(now_in - was_in)
        if obj.proj_weight > 0.0 and len(obj.proj_a):
            nbrs, rows, is_l = obj._proj_adj_slices[edge]
            if len(nbrs):
                nb_z = layers[nbrs]
                if obj.proj_mode == "4dir":
                    old_dz = np.abs(old - nb_z)
                    new_dz = np.abs(tgt - nb_z)
                else:
                    signs = np.where(is_l > 0, 1, -1)
                    old_dz = signs * (old - nb_z) + obj.proj_offset
                    new_dz = signs * (tgt - nb_z) + obj.proj_offset
                dv += obj.proj_scale * float(
                    int(obj.proj_table[rows, new_dz].sum()) - int(obj.proj_table[rows, old_dz].sum())
                )
        if obj.canopy_weight > 0.0 and len(obj.canopy_a):
            nbrs, rows, is_l = obj._canopy_adj_slices[edge]
            if len(nbrs):
                nb_z = layers[nbrs]
                u_arr = np.full(len(nbrs), edge, dtype=np.int64)
                old_c = obj._canopy_pair_costs_vec(
                    u_arr, np.full(len(nbrs), old, dtype=np.int64), nbrs, nb_z, rows, is_l,
                )
                new_c = obj._canopy_pair_costs_vec(
                    u_arr, np.full(len(nbrs), tgt, dtype=np.int64), nbrs, nb_z, rows, is_l,
                )
                dv += obj.canopy_weight * float(new_c.sum() - old_c.sum())
        return dv


def _delta_eval_multi(
    objective: ScaledPillarObjective,
    current: np.ndarray,
    candidate: np.ndarray,
    current_value: float,
    *,
    edge_eval: _EdgeDeltaEvaluator | None = None,
    max_seq_edges: int = 10,
) -> float:
    """Fast exact value evaluation using sequential O(deg) edge deltas for small moves."""
    diff_idx = np.flatnonzero(candidate != current)
    m = len(diff_idx)
    if m == 0:
        return current_value
    if edge_eval is not None and m <= max_seq_edges:
        tmp = current.copy()
        val = current_value
        for idx in diff_idx.tolist():
            tgt = int(candidate[idx])
            val += edge_eval.delta_single(tmp, idx, tgt)
            tmp[idx] = tgt
        return val
    return float(objective.value(candidate))


def _calibrate_fixed_k_temperature(
    objective: ScaledPillarObjective,
    layers: np.ndarray,
    counts: np.ndarray,
    current_value: float,
    cap: int,
    config: Config,
    rng: random.Random,
    hotspots: dict[str, Any] | None,
    *,
    edge_eval: _EdgeDeltaEvaluator | None = None,
) -> float:
    """Calibrate initial SA temperature using strictly full-K legal candidates."""
    moves = config.moves
    weights = config.resolved_move_weights
    total_weight = sum(weights)
    has_guided = config.guided_prob > 0.0 and config.guided_ops_mask != 0 and hotspots is not None
    pos_deltas: list[float] = []
    max_attempts = max(64, 4 * config.temperature_samples)
    for _ in range(max_attempts):
        guided_op = -1
        if has_guided and rng.random() < config.guided_prob:
            guided_op = _pick_active_guided_op_py(hotspots, config.guided_ops_mask, rng)
        if guided_op >= 0:
            cand = _propose_guided_py(objective, layers, cap, guided_op, hotspots, rng)
        else:
            move = pick_weighted_move(moves, weights, total_weight, rng)
            cand = propose(objective, layers, cap, move, rng, compact_result=False)
        if cand is None:
            continue
        ok_k, _ = _check_full_k_candidate(layers, cand, counts, cap)
        if not ok_k:
            continue
        delta = _delta_eval_multi(objective, layers, cand, current_value, edge_eval=edge_eval) - current_value
        if delta > IMPROVEMENT_TOLERANCE:
            pos_deltas.append(delta)
            if len(pos_deltas) >= config.temperature_samples:
                break
    if not pos_deltas:
        return 1e-3
    target_acc = config.target_acceptance
    lo = 1e-9
    hi = max(pos_deltas) / max(1e-9, -math.log(target_acc)) * 2.0 + 1.0
    n = len(pos_deltas)
    for _ in range(48):
        mid = 0.5 * (lo + hi)
        acc = sum(math.exp(-d / mid) for d in pos_deltas) / n
        if acc < target_acc:
            lo = mid
        else:
            hi = mid
    return max(1e-3, 0.5 * (lo + hi))


def solve_strict_fixed_k_sa(
    objective: ScaledPillarObjective,
    initial_layers: Sequence[int] | np.ndarray,
    *,
    budget: int = 8000,
    seed: int = 0,
    verify_every: int = 500,
) -> tuple[np.ndarray, dict[str, Any]]:
    """Run SA with strict fixed-K (zero empty layers) invariant at every accepted state."""
    started_at = time.perf_counter()
    layers = np.asarray(initial_layers, dtype=np.int64).copy()
    if layers.ndim != 1 or len(layers) != objective.problem.n:
        raise ValueError("initial_layers shape mismatch.")
    cap = int(layers.max()) + 1 if len(layers) else 0
    counts = np.bincount(layers, minlength=cap).astype(np.int64)
    if cap == 0 or int(np.min(counts)) < 1:
        raise ValueError(
            f"initial_layers must occupy all K={cap} layers; min count={int(np.min(counts)) if len(counts) else 0}."
        )
    edges = objective.problem.edges
    if len(edges) and np.any(layers[edges[:, 0]] == layers[edges[:, 1]]):
        raise ValueError("initial_layers violates overlap separation.")

    config = objective.config
    rng = random.Random(int(seed))
    current = layers.copy()
    current_value = float(objective.value(current))
    best = current.copy()
    best_value = current_value
    best_counts = counts.copy()
    init_value = current_value

    has_guided = config.guided_prob > 0.0 and config.guided_ops_mask != 0
    edge_eval = _EdgeDeltaEvaluator(objective)
    hotspots = _refresh_python_hotspots(objective, current, config) if (has_guided and budget > 0) else None
    start_temp = (
        _calibrate_fixed_k_temperature(
            objective, current, counts, current_value, cap, config, rng, hotspots, edge_eval=edge_eval,
        )
        if budget > 0
        else 0.0
    )

    moves = config.moves
    weights = config.resolved_move_weights
    total_weight = sum(weights)
    move_stats = {m: {"attempted": 0, "evaluated": 0, "accepted": 0, "empty_rejects": 0} for m in moves}
    guided_stats = {m: {"attempted": 0, "evaluated": 0, "accepted": 0, "empty_rejects": 0} for m in GUIDED_MOVES}
    empty_layer_rejects = 0
    accepts_since_refresh = 0
    iters_since_refresh = 0
    free_edges = [e for e in range(objective.problem.n) if not objective.problem.adjacency[e]]
    all_targets = np.arange(cap, dtype=np.int64)
    trajectory: list[dict[str, Any]] = [
        {"iteration": 0, "value": best_value, "used_layers": cap, "elapsed_seconds": 0.0}
    ]

    for idx in range(int(budget)):
        if has_guided and (
            accepts_since_refresh >= config.guided_refresh_accepts
            or iters_since_refresh >= config.guided_refresh_iters
        ):
            hotspots = _refresh_python_hotspots(objective, current, config)
            accepts_since_refresh = 0
            iters_since_refresh = 0
        iters_since_refresh += 1

        guided_op = -1
        if has_guided and rng.random() < config.guided_prob:
            guided_op = _pick_active_guided_op_py(hotspots, config.guided_ops_mask, rng)

        if guided_op >= 0:
            stats = guided_stats[GUIDED_MOVES[guided_op]]
            stats["attempted"] += 1
            cand = _propose_guided_py(objective, current, cap, guided_op, hotspots, rng)
            if cand is None:
                continue
            ok_k, new_counts = _check_full_k_candidate(current, cand, counts, cap)
            if not ok_k:
                stats["empty_rejects"] += 1
                empty_layer_rejects += 1
                continue
            cand_val = _delta_eval_multi(objective, current, cand, current_value, edge_eval=edge_eval)
        else:
            move = pick_weighted_move(moves, weights, total_weight, rng)
            stats = move_stats[move]
            stats["attempted"] += 1
            if move == "shift" and cap >= 2:
                source, target = rng.sample(range(cap), 2)
                perm = insertion_permutation(cap, source, target)
                cand = perm[current]
                if np.array_equal(cand, current):
                    continue
                new_counts = np.empty_like(counts)
                new_counts[perm] = counts
                if int(np.min(new_counts)) < 1:  # Defensive; permutation preserves counts.
                    stats["empty_rejects"] += 1
                    empty_layer_rejects += 1
                    continue
                cand_val = float(objective.value(cand))
            else:
                cand = propose(objective, current, cap, move, rng, compact_result=False)
                if cand is None:
                    continue
                ok_k, new_counts = _check_full_k_candidate(current, cand, counts, cap)
                if not ok_k:
                    stats["empty_rejects"] += 1
                    empty_layer_rejects += 1
                    continue
                cand_val = _delta_eval_multi(objective, current, cand, current_value, edge_eval=edge_eval)

        stats["evaluated"] += 1
        delta = cand_val - current_value
        temp = start_temp * (0.001 ** (idx / max(1, int(budget) - 1)))
        if delta <= 0.0 or rng.random() < math.exp(-delta / max(temp, 1e-18)):
            stats["accepted"] += 1
            current = cand
            counts = new_counts
            current_value = cand_val
            accepts_since_refresh += 1
            if current_value < best_value - IMPROVEMENT_TOLERANCE:
                best = current.copy()
                best_value = current_value
                best_counts = counts.copy()
                trajectory.append(
                    {
                        "iteration": idx + 1,
                        "value": best_value,
                        "used_layers": int(np.count_nonzero(best_counts > 0)),
                        "elapsed_seconds": time.perf_counter() - started_at,
                    }
                )

        # Occasional strict fixed-K free-edge coordinate polish.
        if free_edges and (idx + 1) % 400 == 0:
            moved_any = False
            for fe in free_edges:
                old_z = int(current[fe])
                if counts[old_z] <= 1:
                    continue
                d_vec = objective.coordinate_deltas(current, fe, all_targets)
                best_t = int(np.argmin(d_vec))
                if best_t != old_z and float(d_vec[best_t]) < -IMPROVEMENT_TOLERANCE:
                    counts[old_z] -= 1
                    counts[best_t] += 1
                    current[fe] = best_t
                    current_value += float(d_vec[best_t])
                    moved_any = True
            if moved_any and current_value < best_value - IMPROVEMENT_TOLERANCE:
                best = current.copy()
                best_value = current_value
                best_counts = counts.copy()

        if verify_every > 0 and (idx + 1) % verify_every == 0:
            exact_v = float(objective.value(current))
            if not math.isclose(exact_v, current_value, rel_tol=1e-8, abs_tol=1e-7):
                raise RuntimeError(
                    f"SA value drift detected at iter {idx + 1}: cached={current_value} vs exact={exact_v}"
                )
            if int(np.min(counts)) < 1 or not np.array_equal(counts, np.bincount(current, minlength=cap)):
                raise RuntimeError(f"Fixed-K count invariant violated at iter {idx + 1}.")

    # Final exact verification and sanity checks.
    exact_best_val = float(objective.value(best))
    final_counts = np.bincount(best, minlength=cap)
    used_layers = int(np.count_nonzero(final_counts > 0))
    if used_layers != cap or int(np.min(final_counts)) < 1:
        raise RuntimeError(f"Final layout violated fixed-K constraint: used={used_layers} vs K={cap}.")
    if len(edges) and np.any(best[edges[:, 0]] == best[edges[:, 1]]):
        raise RuntimeError("Final layout violates overlap separation.")

    return best, {
        "fixed_k": cap,
        "used_layers": used_layers,
        "empty_layer_count": cap - used_layers,
        "budget": int(budget),
        "seed": int(seed),
        "pillar_scale": float(objective.pillar_scale),
        "init_value": init_value,
        "final_value": exact_best_val,
        "start_temperature": start_temp,
        "empty_layer_rejects": empty_layer_rejects,
        "moves": move_stats,
        "guided_moves": guided_stats if has_guided else {},
        "trajectory": trajectory,
        "elapsed_seconds": time.perf_counter() - started_at,
    }


def _rel_path(path: Path) -> str:
    try:
        return str(path.resolve().relative_to(ROOT)).replace("\\", "/")
    except ValueError:
        return str(path.resolve()).replace("\\", "/")


def _verify_bench_manifest(bench_dir: Path) -> dict[str, Any]:
    manifest_path = bench_dir / "manifest.json"
    if not manifest_path.is_file():
        raise FileNotFoundError(f"Bench manifest not found: {manifest_path}")
    bm = json.loads(manifest_path.read_text(encoding="utf-8-sig"))
    commit = str(bm.get("git_commit", ""))
    if not commit.startswith(BENCH_COMMIT[:8]):
        raise RuntimeError(f"Bench commit mismatch: expected {BENCH_COMMIT[:8]}, got {commit!r}.")
    return {
        "manifest_path": _rel_path(manifest_path),
        "manifest_sha256": _sha256_file(manifest_path),
        "bench_git_commit": commit,
    }


def _load_dataset_refs(bench_dir: Path, dataset: str) -> tuple[int, dict[str, float]]:
    ds_dir = bench_dir / "layouts" / dataset
    method_ks: dict[str, int] = {}
    k_ref: int | None = None
    for m in ("greedy_firstfit", "proposed_fixedxy", "proposed_anchored_025", "proposed_free"):
        p = ds_dir / f"{m}_seed0.json"
        if not p.is_file():
            continue
        d = json.loads(p.read_text(encoding="utf-8-sig"))
        z = extract_layers(d)
        method_ks[m] = int(z.max()) + 1 if len(z) else 0
        zsp = d.get("z_spacing", {})
        if isinstance(zsp, dict) and zsp.get("k_ref") is not None and k_ref is None:
            k_ref = int(zsp["k_ref"])
    if k_ref is None:
        raise RuntimeError(f"Missing k_ref for {dataset}.")
    return k_ref, compute_height_references(k_ref, method_ks)


def run_b1_case(
    *,
    dataset: str,
    method: str,
    ref_kind: str,
    variant: str,  # "deff_sb" or "control_1x"
    bench_dir: Path,
    out_dir: Path,
    budget: int = 8000,
    seed: int = 0,
    alpha: float = 0.25,
    gamma: float = 0.25,
    lambda_canopy: float = 1.0,
    lambda_xing: float = 0.05,
    p_def: float = 0.50,
    w_vis: int = DEFAULT_W_VIS,
    mu: float = 0.5,
    eta: float = 0.0,
    reg: float = 1e-5,
) -> dict[str, Any]:
    t0 = time.perf_counter()
    src_path = bench_dir / "layouts" / dataset / f"{method}_seed0.json"
    if not src_path.is_file():
        raise FileNotFoundError(f"Missing source layout: {src_path}")
    src_data = json.loads(src_path.read_text(encoding="utf-8-sig"))
    src_sha = _sha256_file(src_path)
    z_init = extract_layers(src_data)
    fixed_k = int(z_init.max()) + 1
    used_init = int(len(np.unique(z_init)))
    if used_init != fixed_k:
        raise RuntimeError(f"Source layout {src_path} already has empty layers: {used_init} != {fixed_k}.")

    k_ref, refs = _load_dataset_refs(bench_dir, dataset)
    delta_ref = refs["delta_ref"]
    h_ref = refs["H_ref"]
    target_h = float(refs[ref_kind])
    sc = compute_s_factor(fixed_k, target_h, delta_ref)
    s_factor = float(sc["s_factor"])
    delta_eff = float(sc["delta_eff"])
    exp_h_phys = float(sc["expected_total_height_phys"])

    if variant == "deff_sb":
        opt_delta = delta_eff
        opt_pillar_scale = s_factor
    elif variant == "control_1x":
        opt_delta = delta_ref
        opt_pillar_scale = 1.0
    else:
        raise ValueError(f"Unknown variant: {variant!r}")

    # Build problem & ScaledPillarObjective with canopy/proj tables at opt_delta.
    pre_overlaps = extract_overlaps_strtree(src_data)
    problem = prepare_problem(src_data, reg=reg, overlaps=pre_overlaps)
    cfg = Config(
        method="anneal",
        objective="hybrid",
        alpha=alpha,
        gamma=gamma,
        seed=seed,
        reg=reg,
        max_iterations=int(budget),
        layer_cap=fixed_k,
        optimize_free_edges=None,
        penetration_mode="inclusive",
        proj_weight=0.0,
        proj_mode="4dir",
        canopy_weight=lambda_canopy,
        canopy_mu=mu,
        canopy_eta=eta,
        z_step_ratio=opt_delta,
        guided_prob=p_def,
        z_align=False,
    )
    lib_path = DEFAULT_SEARCH_LIBRARY if DEFAULT_SEARCH_LIBRARY.is_file() else None
    objective = ScaledPillarObjective(
        problem,
        cfg,
        pillar_scale=opt_pillar_scale,
        proj_cap=fixed_k,
        canopy_cap=fixed_k,
        native_library=lib_path,
    )
    crossing_table = compute_window_crossing_table(
        src_data, fixed_k, opt_delta, w_vis=w_vis, normalize_canvas="never",
    )
    if lambda_xing > 0.0:
        inject_crossing_table_into_objective(objective, crossing_table, float(lambda_xing))

    z_reopt, sa_stats = solve_strict_fixed_k_sa(
        objective, z_init, budget=budget, seed=seed,
    )

    # Evaluate objective J_s at delta_eff + pillar_scale=s for BOTH posthoc and reopt.
    if variant == "deff_sb":
        obj_js_posthoc = float(objective.value(z_init))
        obj_js_reopt = float(sa_stats["final_value"])
    else:
        obj_js_posthoc = float(sa_stats["init_value"])
        obj_js_reopt = float(sa_stats["final_value"])

    # Evaluate Post-hoc (Exp A equivalent) vs Reopt on the exact same H_box (s_factor, delta_eff).
    ctx_post = build_layout_context(src_data, z_init, delta_ref=delta_ref)
    ctx_reopt = build_layout_context(src_data, z_reopt, delta_ref=delta_ref)
    h_unif = (np.arange(fixed_k, dtype=np.float64) * s_factor).tolist()

    m_post_unif = evaluate_gap_layout_metrics(
        src_data, z_init, h_unif, delta_ref=delta_ref, h_ref=h_ref, ctx=ctx_post,
    )
    m_reopt_unif = evaluate_gap_layout_metrics(
        src_data, z_reopt, h_unif, delta_ref=delta_ref, h_ref=h_ref, ctx=ctx_reopt,
    )

    reuse_tbl = crossing_table if variant == "deff_sb" else None
    cong_post = compute_congestion_at_delta_eff(
        src_data, z_init, delta_eff=delta_eff, num_layers=fixed_k, crossing_table=reuse_tbl,
    )
    wf_post = solve_normalized_water_filling(
        cong_post["congestion"],
        cong_post["pillars"],
        s_factor=s_factor,
        alpha_min=DEFAULT_ALPHA_MIN,
        alpha_max=DEFAULT_ALPHA_MAX,
        beta_pil=0.25,
        beta_reg=0.0,
    )
    m_post_wf = evaluate_gap_layout_metrics(
        src_data, z_init, wf_post["layer_heights"], delta_ref=delta_ref, h_ref=h_ref, ctx=ctx_post,
    )

    cong_reopt = compute_congestion_at_delta_eff(
        src_data, z_reopt, delta_eff=delta_eff, num_layers=fixed_k, crossing_table=reuse_tbl,
    )
    wf_reopt = solve_normalized_water_filling(
        cong_reopt["congestion"],
        cong_reopt["pillars"],
        s_factor=s_factor,
        alpha_min=DEFAULT_ALPHA_MIN,
        alpha_max=DEFAULT_ALPHA_MAX,
        beta_pil=0.25,
        beta_reg=0.0,
    )
    m_reopt_wf = evaluate_gap_layout_metrics(
        src_data, z_reopt, wf_reopt["layer_heights"], delta_ref=delta_ref, h_ref=h_ref, ctx=ctx_reopt,
    )

    inv_audit = audit_invariant_4_prime(
        height_mode=f"b1_{variant}_normalized_fh_wf_deff",
        layers=z_reopt,
        layer_heights=wf_reopt["layer_heights"],
        delta_ref=delta_ref,
        expected_total_height_phys=exp_h_phys,
        s_factor=s_factor,
        overlap_violation_count=m_reopt_wf["overlap_violation_count"],
        penetration_inclusive=m_reopt_wf["penetration_inclusive"],
        reference_penetration_inclusive=int(ctx_reopt["pen_info"]["inclusive"]),
        b_int=m_reopt_wf["b_int"],
        b_unit_h=m_reopt_wf["b_unit_h"],
        b_phys=m_reopt_wf["b_phys"],
        wf_result=wf_reopt,
    )

    out_layouts_dir = out_dir / "layouts_b1" / dataset
    out_layouts_dir.mkdir(parents=True, exist_ok=True)
    out_json = out_layouts_dir / f"{method}__{ref_kind}__{variant}_seed{seed}.json"
    out_rel = _rel_path(out_json)

    out_payload = {
        "nodes": src_data["nodes"],
        "hyperedges": [
            {**edge, "layer": int(lv)}
            for edge, lv in zip(src_data["hyperedges"], z_reopt.tolist(), strict=True)
        ],
        "overlaps": list(problem.overlaps),
        "layer_heights": list(wf_reopt["layer_heights"]),
        "height_mode": f"b1_{variant}_normalized_fh_wf_deff",
        "z_spacing": {
            "mode": f"b1_{variant}_normalized_fh_wf_deff",
            "height_mode": f"b1_{variant}_normalized_fh_wf_deff",
            "ref_kind": ref_kind,
            "variant": variant,
            "z_step_ratio": float(delta_ref),
            "k_ref": int(k_ref),
            "fixed_k": int(fixed_k),
            "s_factor": s_factor,
            "delta_eff": delta_eff,
            "opt_delta_vis": opt_delta,
            "opt_pillar_scale": opt_pillar_scale,
            "expected_total_height_phys": exp_h_phys,
            "actual_total_height_phys": float(inv_audit["actual_total_height"]),
            "u": list(wf_reopt["u"]),
            "delta_h": list(wf_reopt["delta_h"]),
            "delta_min": float(DEFAULT_ALPHA_MIN),
            "delta_max": float(DEFAULT_ALPHA_MAX),
            "beta_pil": 0.25,
            "beta_reg": 0.0,
            "kkt_residual": dict(wf_reopt["kkt_u"]),
            "kkt_residual_dh": dict(wf_reopt["kkt_dh"]),
            "congestion": list(cong_reopt["congestion"]),
            "pillars": list(cong_reopt["pillars"]),
            "invariant_4_prime": inv_audit,
        },
        "exp_b1_sa_stats": sa_stats,
    }
    _atomic_write_text(out_json, json.dumps(out_payload, ensure_ascii=False))

    elapsed = time.perf_counter() - t0
    row = {
        "dataset": dataset,
        "method": method,
        "ref_kind": ref_kind,
        "variant": variant,
        "seed": seed,
        "k_ref": k_ref,
        "fixed_k": fixed_k,
        "used_layers": sa_stats["used_layers"],
        "empty_layer_count": sa_stats["empty_layer_count"],
        "delta_ref": delta_ref,
        "expected_total_height_phys": exp_h_phys,
        "s_factor": s_factor,
        "delta_eff": delta_eff,
        "budget": budget,
        "obj_js_posthoc": obj_js_posthoc,
        "obj_js_reopt": obj_js_reopt,
        "delta_obj_js": obj_js_reopt - obj_js_posthoc,
        "mvar_35_posthoc_unif": m_post_unif["mvar_35"],
        "mvar_35_reopt_unif": m_reopt_unif["mvar_35"],
        "delta_mvar_35_unif": m_reopt_unif["mvar_35"] - m_post_unif["mvar_35"],
        "mvar_35_posthoc_wf": m_post_wf["mvar_35"],
        "mvar_35_reopt_wf": m_reopt_wf["mvar_35"],
        "delta_mvar_35_wf": m_reopt_wf["mvar_35"] - m_post_wf["mvar_35"],
        "mvar_18_posthoc_wf": m_post_wf["mvar_18"],
        "mvar_18_reopt_wf": m_reopt_wf["mvar_18"],
        "delta_mvar_18_wf": m_reopt_wf["mvar_18"] - m_post_wf["mvar_18"],
        "cvr80_35_posthoc_wf": m_post_wf["cvr80_35"],
        "cvr80_35_reopt_wf": m_reopt_wf["cvr80_35"],
        "delta_cvr80_35_wf": m_reopt_wf["cvr80_35"] - m_post_wf["cvr80_35"],
        "sop50_35_posthoc_wf": m_post_wf["sop50_35"],
        "sop50_35_reopt_wf": m_reopt_wf["sop50_35"],
        "delta_sop50_35_wf": m_reopt_wf["sop50_35"] - m_post_wf["sop50_35"],
        "mvar_band_5dv_posthoc_wf": m_post_wf["mvar_band_5dv"],
        "mvar_band_5dv_reopt_wf": m_reopt_wf["mvar_band_5dv"],
        "mvar_band_020h_posthoc_wf": m_post_wf["mvar_band_020h"],
        "mvar_band_020h_reopt_wf": m_reopt_wf["mvar_band_020h"],
        "x25d_posthoc_wf": m_post_wf["x25d"],
        "x25d_reopt_wf": m_reopt_wf["x25d"],
        "b_int_posthoc": m_post_wf["b_int"],
        "b_int_reopt": m_reopt_wf["b_int"],
        "delta_b_int": m_reopt_wf["b_int"] - m_post_wf["b_int"],
        "b_phys_posthoc_wf": m_post_wf["b_phys"],
        "b_phys_reopt_wf": m_reopt_wf["b_phys"],
        "delta_b_phys_wf": m_reopt_wf["b_phys"] - m_post_wf["b_phys"],
        "ink_ratio_posthoc_wf": m_post_wf["ink_ratio_35"],
        "ink_ratio_reopt_wf": m_reopt_wf["ink_ratio_35"],
        "pz_posthoc": m_post_wf["penetration_inclusive"],
        "pz_reopt": m_reopt_wf["penetration_inclusive"],
        "delta_pz": m_reopt_wf["penetration_inclusive"] - m_post_wf["penetration_inclusive"],
        "gap_ratio_reopt_wf": wf_reopt["gap_ratio_max_min"],
        "kkt_u_max_reopt_wf": wf_reopt["kkt_u"]["max_residual"],
        "kkt_dh_max_reopt_wf": wf_reopt["kkt_dh"]["max_residual"],
        "overlap_violations_reopt": m_reopt_wf["overlap_violation_count"],
        "empty_layer_rejects": sa_stats["empty_layer_rejects"],
        "invariant_4p_passed": bool(inv_audit["passed"]),
        "elapsed_seconds": elapsed,
        "layout_json_path": out_rel,
    }
    return {
        "row": row,
        "audit": {"dataset": dataset, "method": method, "ref_kind": ref_kind, "variant": variant, **inv_audit},
        "source_path": _rel_path(src_path),
        "source_sha256": src_sha,
    }


def _parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run Exp B1 (closed-loop strict-fixed-K Z re-optimization at delta_eff & s*B_idx)."
    )
    parser.add_argument("--bench-dir", type=Path, default=BENCH_DIR)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--budget", type=int, default=8000, help="SA iteration budget (default: z_budget_final=8000).")
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument(
        "--include-1x-control",
        action="store_true",
        help="Also run 1x (delta_ref, pillar_scale=1.0) strict-fixed-K re-optimization control.",
    )
    parser.add_argument(
        "--cases",
        nargs="+",
        help="Optional subset specified as dataset:method:ref_kind.",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    started_utc = datetime.now(timezone.utc).isoformat()
    t0 = time.perf_counter()
    args = _parse_args(argv)

    bench_dir = args.bench_dir.resolve()
    out_dir = args.out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    bench_prov = _verify_bench_manifest(bench_dir)

    if args.cases:
        cases = []
        for spec in args.cases:
            parts = spec.split(":")
            if len(parts) != 3:
                raise ValueError(f"Invalid case spec {spec!r}; expected dataset:method:ref_kind.")
            cases.append((parts[0], parts[1], parts[2]))
    else:
        cases = list(DEFAULT_B1_CASES)

    variants = ["deff_sb"] + (["control_1x"] if args.include_1x_control else [])
    rows: list[dict[str, Any]] = []
    audits: list[dict[str, Any]] = []
    inputs: dict[str, str] = {}

    csv_path = out_dir / "exp_b1_comparison.csv"
    audit_path = out_dir / "exp_b1_audit.json"
    manifest_path = out_dir / "exp_b1_manifest.json"

    for ds, method, ref_kind in cases:
        for variant in variants:
            print(f"[exp_b1] start {ds}/{method}/{ref_kind}/{variant} budget={args.budget}", flush=True)
            res = run_b1_case(
                dataset=ds,
                method=method,
                ref_kind=ref_kind,
                variant=variant,
                bench_dir=bench_dir,
                out_dir=out_dir,
                budget=args.budget,
                seed=args.seed,
            )
            rows.append(res["row"])
            audits.append(res["audit"])
            inputs[res["source_path"]] = res["source_sha256"]
            _atomic_write_csv(csv_path, B1_CSV_COLUMNS, rows)
            n_pass = sum(1 for a in audits if a["passed"])
            _atomic_write_text(
                audit_path,
                json.dumps(
                    {
                        "experiment_id": EXPERIMENT_ID,
                        "phase": "exp_b1",
                        "total_checked": len(audits),
                        "total_passed": n_pass,
                        "total_failed": len(audits) - n_pass,
                        "records": audits,
                    },
                    ensure_ascii=False,
                    indent=2,
                ),
            )
            r = res["row"]
            print(
                f"[exp_b1] done {ds}/{method}/{ref_kind}/{variant} "
                f"K={r['used_layers']}/{r['fixed_k']} "
                f"dMVAR35_wf={r['delta_mvar_35_wf']:+.4f} "
                f"dBint={r['delta_b_int']:+.1f} "
                f"dObj={r['delta_obj_js']:+.3f} "
                f"passed={r['invariant_4p_passed']} "
                f"elapsed={r['elapsed_seconds']:.2f}s",
                flush=True,
            )

    n_pass = sum(1 for a in audits if a["passed"])
    manifest = {
        "experiment_id": EXPERIMENT_ID,
        "phase": "exp_b1",
        "started_utc": started_utc,
        "finished_utc": datetime.now(timezone.utc).isoformat(),
        "total_elapsed_seconds": time.perf_counter() - t0,
        "source_benchmark": bench_prov,
        "inputs_sha256": inputs,
        **_git_info(),
        "environment": {
            "python": platform.python_version(),
            "platform": platform.platform(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "shapely": shapely.__version__,
            "geos": shapely.geos_version_string,
            "thread_limits": THREAD_LIMITS,
        },
        "command": sys.argv,
        "parameters": {
            "cases": [list(c) for c in cases],
            "variants": variants,
            "budget": int(args.budget),
            "seed": int(args.seed),
            "alpha": 0.25,
            "gamma": 0.25,
            "lambda_canopy": 1.0,
            "lambda_xing": 0.05,
            "p_def": 0.50,
            "w_vis": DEFAULT_W_VIS,
            "mu": 0.5,
            "eta": 0.0,
            "reg": 1e-5,
            "strict_fixed_k": True,
            "pillar_scale_formula": "B_phys_term = s_factor * B_idx",
        },
        "audit_summary": {
            "total_checked": len(audits),
            "total_passed": n_pass,
            "total_failed": len(audits) - n_pass,
        },
    }
    _atomic_write_text(manifest_path, json.dumps(manifest, ensure_ascii=False, indent=2))
    print(
        f"[exp_b1] complete checked={len(audits)} passed={n_pass} "
        f"failed={len(audits) - n_pass} elapsed={manifest['total_elapsed_seconds']:.2f}s",
        flush=True,
    )
    return 0 if n_pass == len(audits) else 1


if __name__ == "__main__":
    raise SystemExit(main())
