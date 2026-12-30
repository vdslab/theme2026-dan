"""Unit tests, parity checks, and speed benchmark for native compact_search_v5."""

from __future__ import annotations

import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import json
import math
from pathlib import Path
import time
import unittest

import numpy as np

from experiments.visnotes_fixed_height_final_01.compact_search_v5_bridge import (
    CompactSearchV5,
    load_compact_search_v5,
    solve_recal_fixed_k_sa_v5,
)
from experiments.visnotes_fixed_height_gap_01.fixed_height_core import (
    BENCH_DIR,
    compute_s_factor,
)
from experiments.visnotes_fixed_height_gap_01.run_exp_b1 import _load_dataset_refs
from experiments.visnotes_fixed_height_gap_03.run_opt_sa import (
    DEFAULT_ALPHA,
    DEFAULT_GAMMA,
    DEFAULT_LAMBDA_C,
    DEFAULT_LAMBDA_X,
    DEFAULT_MU,
    DEFAULT_P_DEF,
    DEFAULT_REG,
    REBAL_MOVE_WEIGHTS,
    REBAL_P_DEF,
    RecalibratedObjective,
    merge_crossing_tables,
    solve_recal_fixed_k_sa,
)
from experiments.visnotes_readability_metrics import (
    DEFAULT_W_VIS,
    compute_window_crossing_table,
    inject_crossing_table_into_objective,
)
from experiments.visnotes_visibility import extract_layers
from native.compact_search import DEFAULT_LIBRARY as DEFAULT_SEARCH_LIBRARY
from solve_layers_compact import Config, extract_overlaps_strtree
from solve_layers_tree import prepare_problem


def _build_recal_case(
    dataset: str,
    method: str = "proposed_free",
    *,
    dual_elev: bool = False,
    lambda_c: float = 4.0,
    eta: float = 1.0,
    compact_proj_stride: bool = False,
    move_weights: tuple[float, ...] | None = None,
    p_def: float = DEFAULT_P_DEF,
    budget: int = 8000,
):
    layout_path = BENCH_DIR / "layouts" / dataset / f"{method}_seed0.json"
    src_data = json.loads(layout_path.read_text(encoding="utf-8-sig"))
    z_init = extract_layers(src_data)
    fixed_k = int(z_init.max()) + 1
    _k_ref, refs = _load_dataset_refs(BENCH_DIR, dataset)
    delta_ref = float(refs["delta_ref"])
    h_ref = float(refs["H_ref"])
    sc = compute_s_factor(fixed_k, h_ref, delta_ref)
    s_factor = float(sc["s_factor"])
    delta_eff = float(sc["delta_eff"])

    overlaps = extract_overlaps_strtree(src_data)
    problem = prepare_problem(src_data, reg=DEFAULT_REG, overlaps=overlaps)
    gamma_eff = float(DEFAULT_GAMMA * s_factor)
    cfg_kwargs = {}
    if move_weights is not None:
        cfg_kwargs["move_weights"] = tuple(float(w) for w in move_weights)
    cfg = Config(
        method="anneal",
        objective="hybrid",
        alpha=DEFAULT_ALPHA,
        gamma=gamma_eff,
        seed=0,
        reg=DEFAULT_REG,
        max_iterations=budget,
        layer_cap=fixed_k,
        optimize_free_edges=None,
        penetration_mode="inclusive",
        proj_weight=0.0,
        proj_mode="4dir",
        canopy_weight=(0.5 * lambda_c) if dual_elev else lambda_c,
        canopy_mu=DEFAULT_MU,
        canopy_eta=eta,
        z_step_ratio=delta_eff,
        guided_prob=p_def,
        z_align=False,
        **cfg_kwargs,
    )
    lib_path = DEFAULT_SEARCH_LIBRARY if DEFAULT_SEARCH_LIBRARY.is_file() else None
    obj = RecalibratedObjective(
        problem,
        cfg,
        pillar_scale=s_factor,
        proj_cap=fixed_k,
        canopy_cap=fixed_k,
        native_library=lib_path,
        secondary_elevation=18.0 if dual_elev else None,
        secondary_canopy_weight=(0.5 * lambda_c) if dual_elev else 0.0,
    )
    xt_cap = min(fixed_k, DEFAULT_W_VIS + 1) if compact_proj_stride else fixed_k
    xt_35 = compute_window_crossing_table(
        src_data, xt_cap, delta_eff, w_vis=DEFAULT_W_VIS, elevation=35.0, normalize_canvas="never"
    )
    if dual_elev:
        xt_18 = compute_window_crossing_table(
            src_data, xt_cap, delta_eff, w_vis=DEFAULT_W_VIS, elevation=18.0, normalize_canvas="never"
        )
        xt_dual = merge_crossing_tables(xt_35, xt_18)
        inject_crossing_table_into_objective(obj, xt_dual, 0.5 * DEFAULT_LAMBDA_X)
    else:
        inject_crossing_table_into_objective(obj, xt_35, DEFAULT_LAMBDA_X)
    return src_data, problem, obj, z_init, fixed_k, s_factor


def _assert_terms_parity(testcase: unittest.TestCase, py_d: dict, cpp_d: dict, label: str) -> None:
    keys = (
        ("t_pillar", "t_pillar"),
        ("t_quad", "t_quad"),
        ("t_pen", "t_pen"),
        ("t_canopy", "t_canopy"),
        ("t_canopy_35", "t_canopy_35"),
        ("t_canopy_18", "t_canopy_18"),
        ("t_xing", "t_xing"),
        ("raw_b_int", "raw_b_int"),
        ("raw_quad_energy", "raw_quad_energy"),
        ("raw_omega_35", "raw_omega_35"),
        ("raw_omega_18", "raw_omega_18"),
        ("exact_value", "total"),
    )
    max_err = 0.0
    for pk, ck in keys:
        pv = float(py_d[pk])
        cv = float(cpp_d[ck])
        diff = abs(pv - cv)
        scale = max(1.0, abs(pv))
        rel = diff / scale
        max_err = max(max_err, rel)
        testcase.assertLessEqual(
            rel,
            1e-12,
            f"{label} mismatch on {pk}: py={pv:.17g}, cpp={cv:.17g}, abs={diff:.3e}, rel={rel:.3e}",
        )
    testcase.assertEqual(int(py_d["raw_pen"]), int(cpp_d["raw_pen"]), f"{label} raw_pen mismatch")
    testcase.assertEqual(int(py_d["raw_xing"]), int(cpp_d["raw_xing"]), f"{label} raw_xing mismatch")
    print(f"[parity] {label}: max_rel_err={max_err:.3e}", flush=True)


class TestCompactSearchV5(unittest.TestCase):
    def test_abi_version_and_legacy_v1_symbol(self):
        lib, sha = load_compact_search_v5()
        self.assertEqual(int(lib.compact_search_abi_version()), 1)
        self.assertEqual(int(lib.compact_search_v5_abi_version()), 5)
        self.assertEqual(len(sha), 64)
        print(f"[dll] {DEFAULT_SEARCH_LIBRARY} sha256={sha.upper()}", flush=True)

    def test_exact_decomposition_parity_single_and_two_elevation(self):
        for dataset in ("marseille_fixed", "dblp_tpami_2020"):
            for dual_elev in (False, True):
                mode = "two_elev" if dual_elev else "single_elev"
                _src, _prob, obj, z_init, cap, _s = _build_recal_case(
                    dataset, "proposed_free", dual_elev=dual_elev, lambda_c=4.0, eta=1.0
                )
                runner = CompactSearchV5(obj)
                py_d = obj.decompose(z_init)
                cpp_d = runner.eval_terms(z_init, cap=cap)
                _assert_terms_parity(self, py_d, cpp_d, f"{dataset}/{mode}/init")

                # Verify parity also holds after random valid moves (and compact proj_stride).
                best_z, stats = runner.run(
                    z_init,
                    cap=cap,
                    budget=500,
                    seed=7,
                    strict_fixed_k=True,
                    move_weights=REBAL_MOVE_WEIGHTS,
                    p_def=REBAL_P_DEF,
                    temp_mode="adaptive_rw",
                    target_acc=0.45,
                )
                py_after = obj.decompose(best_z)
                _assert_terms_parity(self, py_after, stats["best_terms"], f"{dataset}/{mode}/after500")
                self.assertEqual(stats["used_layers"], cap)
                self.assertEqual(stats["empty_layer_count"], 0)
                edges = obj.problem.edges
                if len(edges):
                    self.assertFalse(bool(np.any(best_z[edges[:, 0]] == best_z[edges[:, 1]])))

    def test_compact_proj_stride_parity(self):
        _src, _prob, obj_full, z_init, cap, _s = _build_recal_case(
            "marseille_fixed", "proposed_free", dual_elev=True, compact_proj_stride=False
        )
        _src2, _prob2, obj_cmp, _z2, _cap2, _s2 = _build_recal_case(
            "marseille_fixed", "proposed_free", dual_elev=True, compact_proj_stride=True
        )
        self.assertLess(obj_cmp.proj_table.shape[1], cap)
        _assert_terms_parity(
            self,
            obj_full.decompose(z_init),
            CompactSearchV5(obj_cmp).eval_terms(z_init, cap=cap),
            "marseille_fixed/two_elev/compact_proj_stride",
        )

    def test_determinism_and_strict_fixed_k_invariants(self):
        _src, prob, obj, z_init, cap, _s = _build_recal_case(
            "marseille_fixed", "proposed_free", dual_elev=True, lambda_c=4.0, eta=1.0
        )
        runner = CompactSearchV5(obj)
        z1, s1 = runner.run(
            z_init, cap=cap, budget=1500, seed=42, strict_fixed_k=True,
            move_weights=REBAL_MOVE_WEIGHTS, p_def=REBAL_P_DEF, temp_mode="adaptive_rw", target_acc=0.45,
        )
        z2, s2 = runner.run(
            z_init, cap=cap, budget=1500, seed=42, strict_fixed_k=True,
            move_weights=REBAL_MOVE_WEIGHTS, p_def=REBAL_P_DEF, temp_mode="adaptive_rw", target_acc=0.45,
        )
        np.testing.assert_array_equal(z1, z2)
        self.assertEqual(s1["final_value"], s2["final_value"])
        self.assertEqual(s1["start_temperature"], s2["start_temperature"])
        self.assertEqual(s1["empty_layer_rejects"], s2["empty_layer_rejects"])
        self.assertEqual(s1["used_layers"], cap)
        self.assertGreaterEqual(int(np.bincount(z1, minlength=cap).min()), 1)
        if len(prob.edges):
            self.assertFalse(bool(np.any(z1[prob.edges[:, 0]] == z1[prob.edges[:, 1]])))
        self.assertGreater(len(s1["curve"]), 1)
        self.assertGreaterEqual(len(s1["trajectory"]), 1)

        # Reject invalid empty-layer initial input in strict_fixed_k mode.
        bad_init = z_init.copy()
        bad_init[bad_init == 0] = 1
        with self.assertRaises(ValueError):
            runner.run(bad_init, cap=cap, budget=10, strict_fixed_k=True)

    def test_speed_benchmark_vs_python_8k(self):
        for dataset in ("dblp_tpami_2020", "vispubdata_2010_2021_lcc"):
            _src, prob, obj, z_init, cap, _s = _build_recal_case(
                dataset,
                "proposed_free",
                dual_elev=True,
                lambda_c=4.0,
                eta=1.0,
                move_weights=REBAL_MOVE_WEIGHTS,
                p_def=REBAL_P_DEF,
                budget=8000,
            )
            t0 = time.perf_counter()
            z_py, s_py = solve_recal_fixed_k_sa(
                obj, z_init, budget=8000, seed=0, temp_mode="heuristic", target_acc=0.20, sample_every=250,
            )
            py_sec = time.perf_counter() - t0

            runner = CompactSearchV5(obj)
            t1 = time.perf_counter()
            z_cpp, s_cpp = runner.run(
                z_init,
                cap=cap,
                budget=8000,
                seed=0,
                strict_fixed_k=True,
                move_weights=REBAL_MOVE_WEIGHTS,
                p_def=REBAL_P_DEF,
                temp_mode="heuristic",
                target_acc=0.20,
                sample_every=250,
            )
            cpp_sec = time.perf_counter() - t1

            # Verify strict invariants & exact final value parity on both outputs.
            self.assertEqual(int(np.count_nonzero(np.bincount(z_cpp, minlength=cap))), cap)
            self.assertEqual(int(np.count_nonzero(np.bincount(z_py, minlength=cap))), cap)
            if len(prob.edges):
                self.assertFalse(bool(np.any(z_cpp[prob.edges[:, 0]] == z_cpp[prob.edges[:, 1]])))
            py_chk = obj.decompose(z_cpp)
            _assert_terms_parity(self, py_chk, s_cpp["best_terms"], f"{dataset}/bench_final")

            speedup = py_sec / max(cpp_sec, 1e-9)
            print(
                f"[bench] {dataset} (n={prob.n}, K={cap}, two_elev, 8000 iters): "
                f"py={py_sec:.3f}s (J={s_py['final_value']:.4f}), "
                f"cpp_v5={cpp_sec:.3f}s (sa={s_cpp['sa_seconds']:.3f}s, J={s_cpp['final_value']:.4f}), "
                f"speedup={speedup:.1f}x, empty_rej={s_cpp['empty_layer_rejects']}",
                flush=True,
            )
            self.assertLessEqual(s_cpp["final_value"], s_cpp["init_value"] + 1e-9)


if __name__ == "__main__":
    unittest.main()
