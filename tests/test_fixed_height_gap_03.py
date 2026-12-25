#!/usr/bin/env python3
"""Unit tests for Phase A core fixes and bit-exact speedups in visnotes_fixed_height_gap_03."""

from __future__ import annotations

import json
import math
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.visnotes_fixed_height_gap_01.fixed_height_core import (
    BENCH_DIR,
    _evaluate_band_mvar_from_cache,
    _evaluate_visibility_from_context,
    build_layout_context,
    compute_congestion_at_delta_eff,
    compute_height_references,
    compute_s_factor,
    evaluate_gap_layout_metrics,
)
from experiments.visnotes_fixed_height_gap_03.core_fast import (
    Vis35Cache,
    batch_count_face_pair_crossings_fast,
    build_layout_context_fast,
    compute_congestion_at_delta_eff_fast,
    compute_window_crossing_table_fast,
    evaluate_band_mvar_full_width,
    evaluate_band_mvar_truncated,
    evaluate_gap_layout_metrics_fast,
    solve_normalized_wf_custom,
)
from experiments.visnotes_readability_metrics import (
    _batch_count_face_pair_crossings,
    compute_window_crossing_table,
)
from experiments.visnotes_visibility import canonical_z_step, extract_layers


def _load_layout(dataset: str, filename: str) -> dict:
    path = BENCH_DIR / "layouts" / dataset / filename
    if not path.is_file():
        raise unittest.SkipTest(f"Missing fixture: {path}")
    return json.loads(path.read_text(encoding="utf-8-sig"))


class TestFixedHeightGap03(unittest.TestCase):
    def test_dblp_thms_2023_wf_ulp_kkt_below_1e12(self) -> None:
        """4*ulp stopping rule brings dblp_thms_2023/proposed_anchored_025/H_ref (bp=2, br=0) below 1e-12."""
        data = _load_layout("dblp_thms_2023", "proposed_anchored_025_seed0.json")
        z = extract_layers(data)
        k_val = int(z.max()) + 1
        k_ref = int(data["z_spacing"]["k_ref"])
        delta_ref = canonical_z_step(k_ref)
        refs = compute_height_references(k_ref, {"proposed_anchored_025": k_val})
        sc = compute_s_factor(k_val, refs["H_ref"], delta_ref)

        cong = compute_congestion_at_delta_eff_fast(
            data, z, delta_eff=sc["delta_eff"], num_layers=k_val,
        )
        wf = solve_normalized_wf_custom(
            cong["congestion"],
            cong["pillars"],
            s_factor=sc["s_factor"],
            alpha_min=0.45,
            alpha_max=2.25,
            beta_pil=2.0,
            beta_reg=0.0,
            strict_kkt=True,
        )
        self.assertTrue(wf["kkt_ok"])
        self.assertLessEqual(wf["kkt_u_max"], 1e-12)
        self.assertLessEqual(wf["kkt_dh_max"], 1e-12)
        self.assertLess(wf["kkt_u_max"], 5e-13)

    def test_batch_crossings_bit_exact_and_edge_cases(self) -> None:
        """cumsum crossing counter matches legacy loop bit-for-bit including zero-count and sub-split."""
        rng = np.random.default_rng(20261225)
        n_faces = 18
        counts = rng.integers(3, 9, size=n_faces, dtype=np.int64)
        # Include one synthetic zero-segment face to exercise zero-prod filtering.
        counts[5] = 0
        offsets = np.zeros(n_faces + 1, dtype=np.int64)
        np.cumsum(counts, out=offsets[1:])
        total_segs = int(offsets[-1])

        sx0 = rng.uniform(0.0, 1.0, size=total_segs)
        sy0 = rng.uniform(0.0, 1.0, size=total_segs)
        sx1 = rng.uniform(0.0, 1.0, size=total_segs)
        sy1 = rng.uniform(0.0, 1.0, size=total_segs)

        pair_u = rng.integers(0, n_faces, size=60, dtype=np.int64)
        pair_v = rng.integers(0, n_faces, size=60, dtype=np.int64)

        # Empty input check.
        empty_u = np.empty(0, dtype=np.int64)
        empty_res = batch_count_face_pair_crossings_fast(
            empty_u, empty_u, sx0, sy0, sx1, sy1, offsets, counts, 0.05,
        )
        self.assertEqual(len(empty_res), 0)

        legacy = _batch_count_face_pair_crossings(
            pair_u, pair_v, sx0, sy0, sx1, sy1, offsets, counts, 0.03,
        )
        fast = batch_count_face_pair_crossings_fast(
            pair_u, pair_v, sx0, sy0, sx1, sy1, offsets, counts, 0.03,
        )
        fast_split = batch_count_face_pair_crossings_fast(
            pair_u, pair_v, sx0, sy0, sx1, sy1, offsets, counts, 0.03, max_seg_pairs=120,
        )
        np.testing.assert_array_equal(fast, legacy)
        np.testing.assert_array_equal(fast_split, legacy)

    def test_bit_exact_parity_crossing_table_and_metrics(self) -> None:
        """core_fast matches fixed_height_core and legacy crossing table with diff == 0.0."""
        for dataset, fname in (
            ("dblp_tpami", "proposed_free_seed0.json"),
            ("marseille_fixed", "proposed_free_seed0.json"),
        ):
            data = _load_layout(dataset, fname)
            z = extract_layers(data)
            k_val = int(z.max()) + 1
            k_ref = int(data["z_spacing"]["k_ref"])
            delta_ref = canonical_z_step(k_ref)
            refs = compute_height_references(k_ref, {"proposed_free": k_val})

            tbl_old = compute_window_crossing_table(
                data, k_val, delta_ref, w_vis=5, normalize_canvas="never",
            )
            tbl_fast = compute_window_crossing_table_fast(
                data, k_val, delta_ref, w_vis=5, normalize_canvas="never",
            )
            np.testing.assert_array_equal(tbl_fast["pair_a"], tbl_old["pair_a"])
            np.testing.assert_array_equal(tbl_fast["pair_b"], tbl_old["pair_b"])
            np.testing.assert_array_equal(tbl_fast["table"], tbl_old["table"])

            cong_old = compute_congestion_at_delta_eff(
                data, z, delta_eff=delta_ref, num_layers=k_val, crossing_table=tbl_old,
            )
            cong_fast = compute_congestion_at_delta_eff_fast(
                data, z, delta_eff=delta_ref, num_layers=k_val, crossing_table=tbl_fast,
            )
            self.assertEqual(cong_fast["congestion"], cong_old["congestion"])
            self.assertEqual(cong_fast["pillars"], cong_old["pillars"])

            # Non-uniform heights to stress grouped layer transforms and band filtering.
            wf = solve_normalized_wf_custom(
                cong_fast["congestion"], cong_fast["pillars"], s_factor=1.0, beta_pil=0.25, beta_reg=0.0,
            )
            heights = np.asarray(wf["layer_heights"], dtype=np.float64)

            ctx_old = build_layout_context(data, z, delta_ref=delta_ref)
            ctx_fast = build_layout_context_fast(data, z, delta_ref=delta_ref, layout_key=f"{dataset}:{fname}")

            m_old = evaluate_gap_layout_metrics(
                data, z, heights, delta_ref=delta_ref, h_ref=refs["H_ref"], ctx=ctx_old,
            )
            m_fast = evaluate_gap_layout_metrics_fast(
                data, z, heights, delta_ref=delta_ref, h_ref=refs["H_ref"], ctx=ctx_fast, full_width_band=False,
            )
            for key, old_val in m_old.items():
                self.assertIn(key, m_fast)
                new_val = m_fast[key]
                if isinstance(old_val, float):
                    self.assertEqual(abs(new_val - old_val), 0.0, msg=f"{dataset} key={key}: {new_val} vs {old_val}")
                else:
                    self.assertEqual(new_val, old_val, msg=f"{dataset} key={key}: {new_val} vs {old_val}")

            # Verify direct band-cache parity on truncated mode.
            vis_old, cache_old = _evaluate_visibility_from_context(
                ctx_old, heights, elevation=35.0, keep_hits_for_bands=True,
            )
            assert cache_old is not None
            b_old = _evaluate_band_mvar_from_cache(
                ctx_old, cache_old, 0.20 * refs["H_ref"], full_mvar=vis_old["mvar"],
            )
            b_fast = evaluate_band_mvar_truncated(
                ctx_fast, cache_old, 0.20 * refs["H_ref"], full_mvar=vis_old["mvar"],
            )
            for k_b in ("mvar_mean", "mvar_weighted", "mvar_min", "densest_mvar", "window_count"):
                self.assertEqual(b_fast[k_b], b_old[k_b], msg=f"{dataset} band {k_b}")

    def test_full_width_020h_excludes_truncated_and_handles_short_stack(self) -> None:
        """Full-width 0.2H skips truncated upper-tail windows and falls back cleanly when d_h > span."""
        data = _load_layout("dblp_tpami_2020", "proposed_free_seed0.json")
        z = extract_layers(data)
        k_val = int(z.max()) + 1
        k_ref = int(data["z_spacing"]["k_ref"])
        delta_ref = canonical_z_step(k_ref)
        refs = compute_height_references(k_ref, {"proposed_free": k_val})
        sc = compute_s_factor(k_val, refs["H_ref"], delta_ref)
        heights = np.arange(k_val, dtype=np.float64) * sc["s_factor"]

        ctx = build_layout_context_fast(data, z, delta_ref=delta_ref, layout_key="tpami2020")
        m_trunc = evaluate_gap_layout_metrics_fast(
            data, z, heights, delta_ref=delta_ref, h_ref=refs["H_ref"], ctx=ctx,
            include_secondary_elev=False, include_crossings=False, full_width_band=False,
        )
        m_fw = evaluate_gap_layout_metrics_fast(
            data, z, heights, delta_ref=delta_ref, h_ref=refs["H_ref"], ctx=ctx,
            include_secondary_elev=False, include_crossings=False, full_width_band=True,
        )

        for key in (
            "mvar_band_020h_min",
            "mvar_band_020h_weighted",
            "mvar_band_020h_densest",
            "mvar_band_020h_mean",
            "mvar_band_020h_windows",
            "mvar_band_020h_truncated_skipped",
            "mvar_band_020h_is_full_width",
        ):
            self.assertIn(key, m_fw)
        self.assertTrue(m_fw["mvar_band_020h_is_full_width"])
        self.assertGreater(m_fw["mvar_band_020h_truncated_skipped"], 0)
        self.assertLess(m_fw["mvar_band_020h_windows"], m_trunc["mvar_band_020h_windows"])
        self.assertEqual(
            m_fw["mvar_band_020h_windows"] + m_fw["mvar_band_020h_truncated_skipped"],
            m_trunc["mvar_band_020h_windows"],
        )

        # Short-stack fallback check: d_h = 10 * H_ref > span.
        vis35, cache35 = _evaluate_visibility_from_context(
            ctx, heights, elevation=35.0, keep_hits_for_bands=True,
        )
        assert cache35 is not None
        b_short = evaluate_band_mvar_full_width(
            ctx, cache35, 10.0 * refs["H_ref"], full_mvar=vis35["mvar"],
        )
        self.assertFalse(b_short["is_full_width"])
        self.assertEqual(b_short["window_count"], 1)
        self.assertEqual(b_short["truncated_skipped"], 0)
        self.assertEqual(b_short["mvar_min"], vis35["mvar"])

    def test_custom_wf_u_min_grid_and_guards(self) -> None:
        """u_min in {0.45, 0.55, 0.65} with alpha_max=2.25 satisfies bounds and KKT <= 1e-12."""
        congestion = [0.05, 0.4, 1.8, 3.5, 0.1, 2.7, 0.02, 1.2]
        pillars = [25, 12, 6, 3, 30, 5, 40, 10]
        for u_min in (0.45, 0.55, 0.65):
            for beta_pil in (0.0, 0.25, 1.0):
                for beta_reg in (0.0, 0.5, 1.0, 2.0):
                    for s_factor in (0.85, 1.0, 2.5):
                        wf = solve_normalized_wf_custom(
                            congestion,
                            pillars,
                            s_factor=s_factor,
                            alpha_min=u_min,
                            alpha_max=2.25,
                            beta_pil=beta_pil,
                            beta_reg=beta_reg,
                            strict_kkt=True,
                        )
                        self.assertTrue(wf["kkt_ok"])
                        self.assertGreaterEqual(wf["u_min"], u_min - 1e-12)
                        self.assertLessEqual(wf["u_max"], 2.25 + 1e-12)
                        self.assertLessEqual(wf["kkt_u_max"], 1e-12)
                        self.assertLessEqual(wf["kkt_dh_max"], 1e-12)
                        self.assertAlmostEqual(sum(wf["u"]), float(len(congestion)), places=11)

        # K <= 1 guard & invalid alpha bounds.
        wf_empty = solve_normalized_wf_custom([], [], alpha_min=0.65, alpha_max=2.25, strict_kkt=True)
        self.assertTrue(wf_empty["trivial_k_le_1"])
        self.assertTrue(wf_empty["kkt_ok"])
        with self.assertRaises(ValueError):
            solve_normalized_wf_custom(congestion, pillars, alpha_min=1.2, alpha_max=2.25)

    def test_vis35_cache_reuse_and_signed_zero(self) -> None:
        """Vis35Cache hits on identical heights (including -0.0 vs +0.0) and avoids redundant work."""
        data = _load_layout("marseille_fixed", "proposed_free_seed0.json")
        z = extract_layers(data)
        k_val = int(z.max()) + 1
        k_ref = int(data["z_spacing"]["k_ref"])
        delta_ref = canonical_z_step(k_ref)
        refs = compute_height_references(k_ref, {"proposed_free": k_val})
        ctx = build_layout_context_fast(data, z, delta_ref=delta_ref, layout_key="marseille_free")
        cache = Vis35Cache(max_band_entries=2, max_scalar_entries=16)

        h1 = np.arange(k_val, dtype=np.float64)
        h1_neg0 = h1.copy()
        h1_neg0[0] = -0.0
        h2 = h1 * 1.25

        m1 = evaluate_gap_layout_metrics_fast(
            data, z, h1, delta_ref=delta_ref, h_ref=refs["H_ref"], ctx=ctx, vis35_cache=cache,
        )
        m1_again = evaluate_gap_layout_metrics_fast(
            data, z, h1_neg0, delta_ref=delta_ref, h_ref=refs["H_ref"], ctx=ctx, vis35_cache=cache,
        )
        m2 = evaluate_gap_layout_metrics_fast(
            data, z, h2, delta_ref=delta_ref, h_ref=refs["H_ref"], ctx=ctx, vis35_cache=cache,
        )
        self.assertEqual(m1, m1_again)
        st = cache.stats()
        self.assertEqual(st["misses_vis35"], 2)
        self.assertEqual(st["hits_vis35"], 1)
        self.assertEqual(st["misses_vis18"], 2)
        self.assertEqual(st["hits_vis18"], 1)
        self.assertEqual(st["hits_band"], 2)
        self.assertEqual(st["hits_xing"], 1)
        self.assertNotEqual(m1["mvar_35"], m2["mvar_35"])


if __name__ == "__main__":
    unittest.main()
