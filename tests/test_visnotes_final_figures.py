"""Tests for Phase 2 paper figure generation and C3 counterfactual verification."""

from __future__ import annotations

import json
from pathlib import Path
import tempfile
import unittest

from experiments.visnotes_final_bench_01.plot_paper_figures import (
    DEFAULT_AGENDA_B_REPORT,
    DEFAULT_C2_CASES,
    DEFAULT_C2_SUMMARY,
    DEFAULT_HGPOLYVIS_SUMMARY,
    DEFAULT_MILP_SUMMARY,
    generate_fig1_from_bench,
    generate_fig2_viewpoint_azimuth,
    generate_fig3_xy_z_c2,
    generate_fig4_viewer_case_study,
    generate_fig5_eval_scaling,
)


class VisNotesFinalFiguresTests(unittest.TestCase):
    def test_fig3_xy_z_paradox_and_c2_repair_outputs_valid_files(self):
        with tempfile.TemporaryDirectory() as td:
            out_dir = Path(td)
            res = generate_fig3_xy_z_c2(
                out_dir=out_dir,
                agenda_b_report_path=DEFAULT_AGENDA_B_REPORT,
                c2_summary_path=DEFAULT_C2_SUMMARY,
                c2_cases_dir=DEFAULT_C2_CASES,
            )
            png = Path(res["png"])
            pdf = Path(res["pdf"])
            self.assertTrue(png.is_file())
            self.assertTrue(pdf.is_file())
            self.assertGreater(png.stat().st_size, 10_000)
            self.assertGreater(pdf.stat().st_size, 5_000)
            self.assertGreater(res["rep_face"]["reg_before"], res["rep_face"]["reg_after"])

    def test_fig2_and_fig5_generate_png_and_pdf(self):
        with tempfile.TemporaryDirectory() as td:
            out_dir = Path(td)
            res2 = generate_fig2_viewpoint_azimuth(bench_dir=None, out_dir=out_dir)
            self.assertTrue(Path(res2["png"]).is_file())
            self.assertTrue(Path(res2["pdf"]).is_file())
            res5 = generate_fig5_eval_scaling(
                bench_dir=None,
                out_dir=out_dir,
                milp_summary_path=DEFAULT_MILP_SUMMARY,
                hgpolyvis_summary_path=DEFAULT_HGPOLYVIS_SUMMARY,
            )
            self.assertTrue(Path(res5["png"]).is_file())
            self.assertTrue(Path(res5["pdf"]).is_file())

    def test_c3_counterfactual_and_fig4_invariants(self):
        root_out = Path(__file__).resolve().parents[1] / "results" / "experiments" / "visnotes_final_bench_01"
        cf_path = root_out / "c3_counterfactual.json"
        if not cf_path.is_file():
            self.skipTest(f"c3_counterfactual.json not generated yet: {cf_path}")
        payload = json.loads(cf_path.read_text(encoding="utf-8"))
        self.assertEqual(payload["pad_norm"], 0.02)
        self.assertIn("dblp_tvcg", payload["datasets"])
        self.assertIn("cleaned_masuta_separated", payload["datasets"])

        dblp = payload["datasets"]["dblp_tvcg"]
        self.assertEqual(dblp["hub_id"], 103)
        self.assertEqual(dblp["local_edge_count"], 87)
        self.assertEqual(dblp["local_clique_lb"], 10)
        self.assertEqual(dblp["local_dsatur_K"], 10)

        for ds_name, ds_obj in payload["datasets"].items():
            rows = ds_obj["rows"]
            conds = {r["condition"] for r in rows}
            self.assertTrue({"greedy-input", "base", "proj35_4dir_w10"}.issubset(conds), ds_name)
            for row in rows:
                self.assertEqual(row["overlap_violation_count"], 0)
                self.assertTrue(row["xy_preserved"])
                self.assertTrue(row["membership_preserved"])
                self.assertEqual(row["xy_preservation_pct"], 100.0)
                self.assertEqual(row["max_xy_deviation"], 0.0)
                self.assertEqual(row["context_z_consistency_rate"], 1.0)
                self.assertEqual(row["az45_tp"] + row["az45_fp"], row["az45_crossing_pairs"])
                self.assertGreaterEqual(row["penetration_count"], row["strict_internal_penetration_count"])
                if row["scope"] == "1hop":
                    self.assertEqual(row["az_details"]["45"]["focus_fp"], 0)
                    self.assertLess(row["independent_relayout_z_match_rate"], 1.0)

        with tempfile.TemporaryDirectory() as td:
            out_dir = Path(td)
            res4 = generate_fig4_viewer_case_study(c3_json_path=cf_path, fig_dir=out_dir)
            self.assertTrue(Path(res4["png"]).is_file())
            self.assertTrue(Path(res4["pdf"]).is_file())

    def test_saved_final_figures_and_fig1_metrics_complete(self):
        fig_dir = Path(__file__).resolve().parents[1] / "results" / "experiments" / "visnotes_final_bench_01" / "figures"
        if not fig_dir.is_dir():
            self.skipTest(f"Figures dir not generated yet: {fig_dir}")
        for stem in (
            "fig1_teaser_1hop",
            "fig2_viewpoint_4dir",
            "fig3_xy_z_paradox_c2_repair",
            "fig4_viewer_case_study",
            "fig5_eval_milp_strtree",
        ):
            self.assertTrue((fig_dir / f"{stem}.png").is_file(), f"Missing {stem}.png")
            self.assertTrue((fig_dir / f"{stem}.pdf").is_file(), f"Missing {stem}.pdf")
        for shot in (
            "viewer_dblp_v103_compare.png",
            "viewer_masuta_sep_v90_compare.png",
            "viewer_organ_uro_v1_compare.png",
        ):
            self.assertTrue((fig_dir / shot).is_file(), f"Missing {shot}")
        m1 = json.loads((fig_dir / "fig1_teaser_metrics.json").read_text(encoding="utf-8"))
        self.assertEqual(m1["focus_edge_count"], 12)
        self.assertEqual(m1["context_edge_count"], 75)
        self.assertEqual(m1["focus_edge_count"] + m1["context_edge_count"], 87)
        self.assertEqual(m1["overlap_violations_first_fit"], 0)
        self.assertEqual(m1["overlap_violations_proposed"], 0)

        with tempfile.TemporaryDirectory() as td:
            res1 = generate_fig1_from_bench(out_dir=Path(td))
            self.assertTrue(Path(res1["png"]).is_file())
            self.assertTrue(Path(res1["pdf"]).is_file())


if __name__ == "__main__":
    unittest.main()
