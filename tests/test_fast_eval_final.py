#!/usr/bin/env python3
"""Parity, speedup, RAM, and hook tests for visnotes_fixed_height_final_01/fast_eval.py."""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import ctypes
from ctypes import wintypes
import gc
import json
import math
from pathlib import Path
import sys
import time
import unittest

import numpy as np
from shapely import STRtree
from shapely.ops import unary_union

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.visnotes_fixed_height_final_01.fast_eval import (
    _MAX_SEG_PAIRS_PER_BATCH,
    CrossingTableCache,
    SharedXYContextCache,
    Vis35Cache,
    attach_wf_layer_heights,
    build_layout_context_fast,
    compute_congestion_at_delta_eff_fast,
    compute_window_crossing_table_fast,
    effective_crossing_cap,
    evaluate_gap_layout_metrics_fast,
    extract_serialized_layer_heights,
    serialize_layer_heights,
    solve_normalized_wf_custom,
)
from experiments.visnotes_fixed_height_gap_01.fixed_height_core import (
    BENCH_DIR,
    compute_height_references,
    compute_s_factor,
)
from experiments.visnotes_fixed_height_gap_03 import core_fast as cf
from experiments.visnotes_goldilocks_co_layout import (
    GoldilocksCoLayoutConfig,
    solve_goldilocks_co_layout,
)
from experiments.visnotes_readability_metrics import (
    compute_gap_crossing_density,
    evaluate_window_crossing_penalty,
)
from experiments.visnotes_visibility import canonical_z_step, extract_layers


def _load_layout(dataset: str, filename: str) -> dict:
    path = BENCH_DIR / "layouts" / dataset / filename
    if not path.is_file():
        raise unittest.SkipTest(f"Missing fixture: {path}")
    return json.loads(path.read_text(encoding="utf-8-sig"))


def _memory_snapshot_mb() -> dict[str, float]:
    """Read Windows process WorkingSet and system available RAM safely."""
    out: dict[str, float] = {}
    if sys.platform != "win32":
        return out

    class _MEMORYSTATUSEX(ctypes.Structure):
        _fields_ = [
            ("dwLength", wintypes.DWORD),
            ("dwMemoryLoad", wintypes.DWORD),
            ("ullTotalPhys", ctypes.c_uint64),
            ("ullAvailPhys", ctypes.c_uint64),
            ("ullTotalPageFile", ctypes.c_uint64),
            ("ullAvailPageFile", ctypes.c_uint64),
            ("ullTotalVirtual", ctypes.c_uint64),
            ("ullAvailVirtual", ctypes.c_uint64),
            ("ullAvailExtendedVirtual", ctypes.c_uint64),
        ]

    class _PROCESS_MEMORY_COUNTERS(ctypes.Structure):
        _fields_ = [
            ("cb", wintypes.DWORD),
            ("PageFaultCount", wintypes.DWORD),
            ("PeakWorkingSetSize", ctypes.c_size_t),
            ("WorkingSetSize", ctypes.c_size_t),
            ("QuotaPeakPagedPoolUsage", ctypes.c_size_t),
            ("QuotaPagedPoolUsage", ctypes.c_size_t),
            ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t),
            ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
            ("PagefileUsage", ctypes.c_size_t),
            ("PeakPagefileUsage", ctypes.c_size_t),
        ]

    ms = _MEMORYSTATUSEX()
    ms.dwLength = ctypes.sizeof(_MEMORYSTATUSEX)
    k32 = ctypes.windll.kernel32
    psapi = ctypes.windll.psapi
    k32.GetCurrentProcess.restype = wintypes.HANDLE
    psapi.GetProcessMemoryInfo.argtypes = [
        wintypes.HANDLE,
        ctypes.POINTER(_PROCESS_MEMORY_COUNTERS),
        wintypes.DWORD,
    ]
    psapi.GetProcessMemoryInfo.restype = wintypes.BOOL
    if k32.GlobalMemoryStatusEx(ctypes.byref(ms)):
        out["sys_avail_mb"] = round(ms.ullAvailPhys / (1024.0 * 1024.0), 1)
        out["sys_load_pct"] = float(ms.dwMemoryLoad)

    pmc = _PROCESS_MEMORY_COUNTERS()
    pmc.cb = ctypes.sizeof(_PROCESS_MEMORY_COUNTERS)
    if psapi.GetProcessMemoryInfo(k32.GetCurrentProcess(), ctypes.byref(pmc), pmc.cb):
        out["ws_mb"] = round(pmc.WorkingSetSize / (1024.0 * 1024.0), 1)
        out["peak_ws_mb"] = round(pmc.PeakWorkingSetSize / (1024.0 * 1024.0), 1)
    return out


def _independent_window_mvar(ctx: dict, heights: np.ndarray, h_lo: float, h_hi: float) -> float:
    """Direct uncached unary_union visibility check for one physical height window [h_lo, h_hi]."""
    delta_ref = float(ctx["delta_ref"])
    face_layers = ctx["face_layers"]
    phys_face_h = heights[face_layers] * delta_ref
    members = np.flatnonzero((phys_face_h >= h_lo - 1e-12) & (phys_face_h <= h_hi + 1e-12)).tolist()
    if len(members) <= 1:
        return 1.0
    member_set = set(members)
    face_proj_areas = ctx["face_norm_areas"] * math.sin(math.radians(35.0))
    from experiments.visnotes_fixed_height_final_01.fast_eval import _project_polys_grouped

    sub_sum = 0.0
    for az_idx in range(len(ctx["azimuths"])):
        pp = _project_polys_grouped(ctx, 35.0, az_idx, heights, len(face_layers))
        left, right = STRtree(pp).query(pp, predicate="intersects")
        mask = face_layers[left] > face_layers[right]
        occ: dict[int, list[int]] = {}
        for u, v in zip(left[mask].tolist(), right[mask].tolist(), strict=True):
            if u in member_set and v in member_set:
                occ.setdefault(v, []).append(u)
        az_sum = 0.0
        for v in members:
            us = occ.get(v)
            if not us:
                az_sum += 1.0
                continue
            denom = float(face_proj_areas[v])
            if denom <= 0.0:
                az_sum += 1.0
                continue
            uu = pp[us[0]] if len(us) == 1 else unary_union([pp[u] for u in us])
            if not uu.is_valid:
                uu = uu.buffer(0)
            inter = pp[v].intersection(uu)
            oa = float(inter.area) if inter is not None and not inter.is_empty else 0.0
            az_sum += 1.0 - min(1.0, max(0.0, oa / denom))
        sub_sum += az_sum
    return float(sub_sum / (len(ctx["azimuths"]) * len(members)))


class TestFastEvalFinal(unittest.TestCase):
    def test_defaults_and_memory_guards(self) -> None:
        self.assertEqual(_MAX_SEG_PAIRS_PER_BATCH, 500_000)
        self.assertEqual(Vis35Cache().max_band_entries, 1)
        self.assertEqual(effective_crossing_cap(135, 5), 6)
        self.assertEqual(effective_crossing_cap(4, 5), 4)
        self.assertEqual(effective_crossing_cap(0, 5), 1)

    def test_layer_heights_serialization_helpers(self) -> None:
        wf = {
            "layer_heights": [0.0, 0.8, 2.0, 3.0],
            "s_factor": 1.25,
            "alpha_min": 0.45,
            "alpha_max": 2.25,
            "beta_pil": 0.25,
            "beta_reg": 2.0,
            "u_min": 0.64,
            "u_max": 0.96,
            "gap_ratio_max_min": 1.5,
        }
        ser = serialize_layer_heights(wf["layer_heights"], z_spacing=wf, delta_ref=0.01, h_ref=0.03)
        self.assertEqual(ser["num_layers"], 4)
        self.assertEqual(len(ser["delta_h"]), 3)
        self.assertAlmostEqual(ser["total_height_phys"], 0.03, places=15)
        np.testing.assert_allclose(extract_serialized_layer_heights(ser), [0.0, 0.8, 2.0, 3.0])

        base_layout = {"nodes": [], "hyperedges": []}
        attached = attach_wf_layer_heights(base_layout, wf, delta_ref=0.01, h_ref=0.03, k_ref=4)
        self.assertNotIn("layer_heights", base_layout)
        np.testing.assert_allclose(extract_serialized_layer_heights(attached, k_count=4), [0.0, 0.8, 2.0, 3.0])
        self.assertEqual(attached["z_spacing"]["k_ref"], 4)

    def test_shared_xy_context_cache_across_greedy_and_fixedxy(self) -> None:
        d_greedy = _load_layout("marseille_fixed", "greedy_firstfit_seed0.json")
        d_fixed = _load_layout("marseille_fixed", "proposed_fixedxy_seed0.json")
        z_g = extract_layers(d_greedy)
        z_f = extract_layers(d_fixed)
        k_ref = int(d_fixed["z_spacing"]["k_ref"])
        delta_ref = canonical_z_step(k_ref)

        xy_cache = SharedXYContextCache(max_entries=2)
        ctx_g = build_layout_context_fast(
            d_greedy, z_g, delta_ref=delta_ref,
            shared_xy_cache=xy_cache,
            include_secondary_elev=False,
            include_secondary_rings=False,
        )
        ctx_f = build_layout_context_fast(
            d_fixed, z_f, delta_ref=delta_ref,
            shared_xy_cache=xy_cache,
            include_secondary_elev=False,
            include_secondary_rings=False,
        )
        self.assertEqual(xy_cache.misses, 1)
        self.assertEqual(xy_cache.hits, 1)
        self.assertIs(ctx_g["xy_cache"], ctx_f["xy_cache"])
        self.assertEqual(ctx_g["x2d"], ctx_f["x2d"])
        self.assertNotIn(18.0, ctx_g["xy_cache"]["ring_geom_by_elev"])
        self.assertNotIn(18.0, ctx_g["xy_cache"]["base_polys_by_elev"])

    def test_include_5dv_band_false_default(self) -> None:
        data = _load_layout("marseille_fixed", "proposed_free_seed0.json")
        z = extract_layers(data)
        k_val = int(z.max()) + 1
        k_ref = int(data["z_spacing"]["k_ref"])
        delta_ref = canonical_z_step(k_ref)
        refs = compute_height_references(k_ref, {"proposed_free": k_val})
        heights = np.arange(k_val, dtype=np.float64)

        m_def = evaluate_gap_layout_metrics_fast(
            data, z, heights, delta_ref=delta_ref, h_ref=refs["H_ref"],
            include_secondary_elev=False,
        )
        self.assertIsNone(m_def["mvar_band_5dv"])
        self.assertIsNone(m_def["x25d_band_5dv"])
        self.assertIsNotNone(m_def["mvar_band_020h_min"])
        self.assertIsNotNone(m_def["x25d_band_020h"])
        self.assertIsNone(m_def["mvar_18"])

    def test_parity_marseille_and_tpami_full_vs_core_fast(self) -> None:
        for dataset, fname, method in (
            ("marseille_fixed", "proposed_free_seed0.json", "proposed_free"),
            ("dblp_tpami_2020", "proposed_free_seed0.json", "proposed_free"),
        ):
            data = _load_layout(dataset, fname)
            z = extract_layers(data)
            k_val = int(z.max()) + 1
            k_ref = int(data["z_spacing"]["k_ref"])
            delta_ref = canonical_z_step(k_ref)
            refs = compute_height_references(k_ref, {method: k_val})
            sc = compute_s_factor(k_val, refs["H_ref"], delta_ref)
            d_eff = sc["delta_eff"]

            gc.collect()
            mem0 = _memory_snapshot_mb()
            t0 = time.perf_counter()
            tbl_old = cf.compute_window_crossing_table_fast(
                data, k_val, d_eff, w_vis=5, normalize_canvas="never",
            )
            cong_old = cf.compute_congestion_at_delta_eff_fast(
                data, z, delta_eff=d_eff, num_layers=k_val, crossing_table=tbl_old,
            )
            wf_old = cf.solve_normalized_wf_custom(
                cong_old["congestion"], cong_old["pillars"],
                s_factor=sc["s_factor"], alpha_min=0.45, alpha_max=2.25, beta_pil=0.25, beta_reg=2.0,
            )
            heights_old = np.asarray(wf_old["layer_heights"], dtype=np.float64)
            ctx_old = cf.build_layout_context_fast(data, z, delta_ref=delta_ref, layout_key=f"{dataset}:old")
            m_old = cf.evaluate_gap_layout_metrics_fast(
                data, z, heights_old, delta_ref=delta_ref, h_ref=refs["H_ref"], ctx=ctx_old, full_width_band=True,
            )
            t_old = time.perf_counter() - t0
            mem_old = _memory_snapshot_mb()
            del ctx_old
            gc.collect()

            t1 = time.perf_counter()
            tcache = CrossingTableCache(max_entries=2)
            ctx_new = build_layout_context_fast(
                data, z, delta_ref=delta_ref, layout_key=f"{dataset}:new",
                include_secondary_elev=True, include_secondary_rings=False,
            )
            cong_new = compute_congestion_at_delta_eff_fast(
                data, z, delta_eff=d_eff, num_layers=k_val, ctx=ctx_new, table_cache=tcache,
            )
            wf_new = solve_normalized_wf_custom(
                cong_new["congestion"], cong_new["pillars"],
                s_factor=sc["s_factor"], alpha_min=0.45, alpha_max=2.25, beta_pil=0.25, beta_reg=2.0,
            )
            heights_new = np.asarray(wf_new["layer_heights"], dtype=np.float64)
            m_new = evaluate_gap_layout_metrics_fast(
                data, z, heights_new, delta_ref=delta_ref, h_ref=refs["H_ref"],
                ctx=ctx_new, include_secondary_elev=True, include_5dv_band=True, full_width_band=True,
            )
            t_new = time.perf_counter() - t1
            mem_new = _memory_snapshot_mb()

            cap_eff = effective_crossing_cap(k_val, 5)
            tbl_compact = compute_window_crossing_table_fast(
                data, cap_eff, d_eff, w_vis=5, normalize_canvas="never",
                xy_cache=ctx_new["xy_cache"], truncate_to_window=True,
            )
            self.assertEqual(tbl_compact["table"].shape, (tbl_old["table"].shape[0], cap_eff))
            np.testing.assert_array_equal(tbl_compact["pair_a"], tbl_old["pair_a"])
            np.testing.assert_array_equal(tbl_compact["pair_b"], tbl_old["pair_b"])
            np.testing.assert_array_equal(tbl_compact["table"], tbl_old["table"][:, :cap_eff])
            self.assertEqual(
                evaluate_window_crossing_penalty(tbl_compact, z, lambda_xing=0.05),
                evaluate_window_crossing_penalty(tbl_old, z, lambda_xing=0.05),
            )
            rx_o, nx_o, tot_o = compute_gap_crossing_density(tbl_old, z, num_layers=k_val)
            rx_n, nx_n, tot_n = compute_gap_crossing_density(tbl_compact, z, num_layers=k_val)
            np.testing.assert_allclose(rx_n, rx_o, rtol=0.0, atol=1e-12)
            np.testing.assert_allclose(nx_n, nx_o, rtol=0.0, atol=1e-12)
            self.assertLessEqual(abs(tot_n - tot_o), 1e-12)

            max_cong_diff = float(np.max(np.abs(np.asarray(cong_new["congestion"]) - np.asarray(cong_old["congestion"]))))
            max_h_diff = float(np.max(np.abs(heights_new - heights_old)))
            self.assertEqual(cong_new["pillars"], cong_old["pillars"])
            self.assertLessEqual(max_cong_diff, 1e-12)
            self.assertLessEqual(max_h_diff, 1e-12)

            max_metric_diff = 0.0
            for key, old_val in m_old.items():
                self.assertIn(key, m_new)
                new_val = m_new[key]
                if old_val is None:
                    self.assertIsNone(new_val)
                elif isinstance(old_val, float):
                    if math.isinf(old_val):
                        self.assertEqual(old_val, new_val)
                    else:
                        diff = abs(new_val - old_val)
                        max_metric_diff = max(max_metric_diff, diff)
                        self.assertLessEqual(diff, 1e-12, msg=f"{dataset} {key}: {new_val} vs {old_val} ({diff:.3e})")
                else:
                    self.assertEqual(new_val, old_val, msg=f"{dataset} {key}: {new_val} vs {old_val}")

            self.assertEqual(len(m_new["layer_heights"]), k_val)
            self.assertNotIn(18.0, ctx_new["xy_cache"]["ring_geom_by_elev"])
            print(
                f"[BENCH] {dataset}/{method} K={k_val}: "
                f"core_fast={t_old:.2f}s fast_eval={t_new:.2f}s speedup={t_old / max(t_new, 1e-9):.2f}x "
                f"cong_diff={max_cong_diff:.2e} h_diff={max_h_diff:.2e} metric_diff={max_metric_diff:.2e} "
                f"tbl_cols={tbl_old['table'].shape[1]}->{cap_eff} "
                f"mem0={mem0} mem_old={mem_old} mem_new={mem_new}",
                flush=True,
            )
            del tbl_old, tbl_compact, cong_old, cong_new, m_old, m_new, ctx_new, tcache
            gc.collect()

    def test_parity_blind2d_k135_exact_and_speed(self) -> None:
        """Exact <=1e-12 parity on high-K Blind-2D (dblp_tvcg_2013_2020, K=135)."""
        data = _load_layout("dblp_tvcg_2013_2020", "blind_goldilocks_2d_seed0.json")
        z = extract_layers(data)
        k_val = int(z.max()) + 1
        self.assertGreaterEqual(k_val, 100)
        k_ref = int(data["z_spacing"]["k_ref"])
        delta_ref = canonical_z_step(k_ref)
        refs = compute_height_references(k_ref, {"blind_goldilocks_2d": k_val})
        sc = compute_s_factor(k_val, refs["H_ref"], delta_ref)
        d_eff = sc["delta_eff"]

        # Measure fast_eval FULL (ctx + cong w/ cap=6 + WF + vis35 + prefix 0.20H + vis18 + vec x25d)
        gc.collect()
        mem0 = _memory_snapshot_mb()
        t_new0 = time.perf_counter()
        ctx_new = build_layout_context_fast(
            data, z, delta_ref=delta_ref, layout_key="blind2d:new",
            include_secondary_elev=True, include_secondary_rings=False,
        )
        t_ctx_new = time.perf_counter() - t_new0
        t_c0 = time.perf_counter()
        cong_new = compute_congestion_at_delta_eff_fast(
            data, z, delta_eff=d_eff, num_layers=k_val, ctx=ctx_new,
        )
        t_cong_new = time.perf_counter() - t_c0
        wf_new = solve_normalized_wf_custom(
            cong_new["congestion"], cong_new["pillars"],
            s_factor=sc["s_factor"], alpha_min=0.45, alpha_max=2.25, beta_pil=0.25, beta_reg=2.0,
        )
        heights = np.asarray(wf_new["layer_heights"], dtype=np.float64)
        t_e0 = time.perf_counter()
        m_new = evaluate_gap_layout_metrics_fast(
            data, z, heights, delta_ref=delta_ref, h_ref=refs["H_ref"],
            ctx=ctx_new, include_secondary_elev=True, include_5dv_band=False, full_width_band=True,
        )
        t_eval_new = time.perf_counter() - t_e0
        t_total_new = time.perf_counter() - t_new0
        mem_new = _memory_snapshot_mb()

        # Verify crossing table compact cap=6 parity vs full cap=135 table
        t_tbl0 = time.perf_counter()
        tbl_old = cf.compute_window_crossing_table_fast(
            data, k_val, d_eff, w_vis=5, normalize_canvas="never",
        )
        t_tbl_old = time.perf_counter() - t_tbl0
        cap_eff = effective_crossing_cap(k_val, 5)
        self.assertEqual(cap_eff, 6)
        self.assertEqual(tbl_old["table"].shape[1], k_val)
        # Columns 6..134 are strictly zero for w_vis=5
        self.assertEqual(int(np.count_nonzero(tbl_old["table"][:, cap_eff:])), 0)
        cong_old = cf.compute_congestion_at_delta_eff_fast(
            data, z, delta_eff=d_eff, num_layers=k_val, crossing_table=tbl_old,
        )
        max_cong_diff = float(np.max(np.abs(np.asarray(cong_new["congestion"]) - np.asarray(cong_old["congestion"]))))
        self.assertEqual(cong_new["pillars"], cong_old["pillars"])
        self.assertLessEqual(max_cong_diff, 1e-12)

        # Verify core_fast parity on all non-band metrics (full 115-window core_fast b20 exceeds 500s)
        ctx_old = cf.build_layout_context_fast(data, z, delta_ref=delta_ref, layout_key="blind2d:old")
        t_eo0 = time.perf_counter()
        m_old_nb = cf.evaluate_gap_layout_metrics_fast(
            data, z, heights, delta_ref=delta_ref, h_ref=refs["H_ref"],
            ctx=ctx_old, include_secondary_elev=True, include_band_metrics=False, include_crossings=True,
        )
        t_eval_old_nb = time.perf_counter() - t_eo0
        max_metric_diff = 0.0
        for key, old_val in m_old_nb.items():
            if key in ("mvar_band_5dv", "x25d_band_5dv"):
                continue
            if old_val is None:
                continue
            new_val = m_new[key]
            if isinstance(old_val, float):
                if math.isinf(old_val):
                    self.assertEqual(old_val, new_val)
                else:
                    diff = abs(new_val - old_val)
                    max_metric_diff = max(max_metric_diff, diff)
                    self.assertLessEqual(diff, 1e-12, msg=f"blind2d {key}: {new_val} vs {old_val} ({diff:.3e})")
            else:
                self.assertEqual(new_val, old_val, msg=f"blind2d {key}: {new_val} vs {old_val}")

        # Verify exact 0.20H prefix band parity against independent uncached unary_union on min window.
        from experiments.visnotes_fixed_height_final_01.fast_eval import (
            _evaluate_visibility_from_context_fast,
            evaluate_band_mvar_full_width,
        )
        v35_chk, c35_chk = _evaluate_visibility_from_context_fast(
            ctx_new, heights, elevation=35.0, keep_hits_for_bands=True, max_band_delta_h=0.20 * refs["H_ref"],
        )
        assert c35_chk is not None
        b20_chk = evaluate_band_mvar_full_width(ctx_new, c35_chk, 0.20 * refs["H_ref"], full_mvar=v35_chk["mvar"])
        ref_min_win = _independent_window_mvar(ctx_new, heights, b20_chk["min_h_start"], b20_chk["min_h_end"])
        ref_den_win = _independent_window_mvar(ctx_new, heights, b20_chk["densest_h_start"], b20_chk["densest_h_end"])
        min_diff = abs(b20_chk["mvar_min"] - ref_min_win)
        den_diff = abs(b20_chk["densest_mvar"] - ref_den_win)
        self.assertLessEqual(min_diff, 1e-12, msg=f"b20 min diff={min_diff:.3e}")
        self.assertLessEqual(den_diff, 1e-12, msg=f"b20 densest diff={den_diff:.3e}")

        print(
            f"[BENCH] dblp_tvcg_2013_2020/blind_goldilocks_2d K={k_val}: "
            f"fast_total={t_total_new:.2f}s (ctx={t_ctx_new:.2f}s cong={t_cong_new:.2f}s xtbl={cong_new['crossing_table_seconds']:.2f}s eval+b20={t_eval_new:.2f}s) "
            f"| core_fast_xtbl={t_tbl_old:.2f}s core_fast_eval_noband={t_eval_old_nb:.2f}s "
            f"| tbl_cols={k_val}->{cap_eff} cong_diff={max_cong_diff:.2e} metric_diff={max_metric_diff:.2e} "
            f"b20_min_diff={min_diff:.2e} b20_den_diff={den_diff:.2e} mem0={mem0} mem_new={mem_new}",
            flush=True,
        )
        del tbl_old, cong_old, cong_new, ctx_old, ctx_new, c35_chk
        gc.collect()

    def test_skip_final_eval_and_fast_xing_hook_tpami_fixedxy(self) -> None:
        raw_path = ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tpami_2020.json"
        if not raw_path.is_file():
            raise unittest.SkipTest(f"Missing fixture: {raw_path}")
        raw_data = json.loads(raw_path.read_text(encoding="utf-8-sig"))
        cfg_default = GoldilocksCoLayoutConfig(mode="fixed", seed=0, z_budget_final=800)

        t0 = time.perf_counter()
        layout_full, rep_full = solve_goldilocks_co_layout(raw_data, cfg_default)
        dt_full = time.perf_counter() - t0

        t1 = time.perf_counter()
        layout_skip, rep_skip = solve_goldilocks_co_layout(
            raw_data,
            cfg_default,
            skip_final_eval=True,
            crossing_table_fn=compute_window_crossing_table_fast,
        )
        dt_skip = time.perf_counter() - t1

        self.assertFalse(rep_full["final_evaluation"].get("skipped", False))
        self.assertTrue(rep_skip["final_evaluation"].get("skipped", False))
        self.assertTrue(rep_skip["geometric_bounds"].get("skipped", False))

        self.assertEqual(layout_full["nodes"], layout_skip["nodes"])
        self.assertEqual(layout_full["hyperedges"], layout_skip["hyperedges"])
        self.assertEqual(layout_full["overlaps"], layout_skip["overlaps"])
        self.assertEqual(layout_full["layer_heights"], layout_skip["layer_heights"])
        z_full = {k: v for k, v in layout_full["z_spacing"].items() if not k.endswith("_seconds")}
        z_skip = {k: v for k, v in layout_skip["z_spacing"].items() if not k.endswith("_seconds")}
        self.assertEqual(z_full, z_skip)

        print(
            f"[BENCH] dblp_tpami_2020/fixedxy (budget=800): "
            f"default={dt_full:.2f}s skip_final_eval+fast_xing={dt_skip:.2f}s speedup={dt_full / max(dt_skip, 1e-9):.2f}x",
            flush=True,
        )


if __name__ == "__main__":
    unittest.main()
