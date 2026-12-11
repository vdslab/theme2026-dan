"""Unit tests for Phase 2 structure-aware multilevel XY initialization."""

from __future__ import annotations

from collections import Counter
import copy
import json
from pathlib import Path
import sys
import time
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.free_xy_coopt_01.metrics_and_bounds import (
    diagnose_overlaps_and_bounds,
    evaluate_layout_unified,
    inspect_polygon_validity,
)
from experiments.free_xy_coopt_01.multilevel_init import (
    multilevel_initialize_payload,
    multilevel_initialize_xy,
)
from solve_polygon_layout import assert_preserved


class TestFreeXyMultilevelInit(unittest.TestCase):
    def test_synthetic_multicomponent_multiset_100_percent_preservation(self):
        # Mix isolated node, 1-node edge, 2-node edge, repeated-node multiset edge,
        # structural twins, pendant leaves, and two disconnected components.
        nodes = [
            {"id": "v0", "x": 0.0, "y": 0.0, "label": "A"},
            {"id": "v1", "x": 0.0, "y": 0.0, "label": "B"},
            {"id": "v2", "x": 0.0, "y": 0.0, "label": "C"},
            {"id": "v3", "x": 0.0, "y": 0.0, "label": "D"},
            {"id": "v4", "x": 0.0, "y": 0.0, "label": "E"},
            {"id": "v5", "x": 0.0, "y": 0.0, "label": "F"},
            {"id": "v6", "x": 0.0, "y": 0.0, "label": "G"},
            {"id": "v7", "x": 0.0, "y": 0.0, "label": "H"},
            {"id": "iso", "x": 0.0, "y": 0.0, "label": "ISO"},
        ]
        hyperedges = [
            {"id": "e_face1", "nodes": ["v0", "v1", "v2", "v3"], "layer": 0},
            {"id": "e_face2", "nodes": ["v2", "v3", "v4", "v5"], "layer": 1},
            {"id": "e_face3", "nodes": ["v0", "v1", "v4"], "layer": 2},
            {"id": "e_pair", "nodes": ["v6", "v7"], "layer": 0},
            {"id": "e_singleton", "nodes": ["iso"], "layer": 0},
        ]
        orig_nodes = copy.deepcopy(nodes)
        orig_edges = copy.deepcopy(hyperedges)

        res = multilevel_initialize_xy(nodes, hyperedges, seed=0)
        # Input must remain untouched
        self.assertEqual(nodes, orig_nodes)
        self.assertEqual(hyperedges, orig_edges)

        out_nodes = res["nodes"]
        out_edges = res["hyperedges"]
        self.assertEqual([n["id"] for n in out_nodes], [n["id"] for n in orig_nodes])
        self.assertEqual([e["id"] for e in out_edges], [e["id"] for e in orig_edges])
        self.assertTrue(np.isfinite(res["xy"]).all())

        for e_in, e_out in zip(orig_edges, out_edges):
            self.assertEqual(Counter(e_in["nodes"]), Counter(e_out["nodes"]))
            self.assertEqual(e_in["layer"], e_out["layer"])

        # All >=3-unique faces must be simple, non-crossing, and non-pinched
        val = inspect_polygon_validity({"nodes": out_nodes, "hyperedges": out_edges})
        self.assertEqual(val["invalid_or_self_crossing"], 0)
        self.assertEqual(val["pinched_or_degenerate"], 0)

        # Also verify exact multiset preservation when an input hyperedge repeats a node ID
        edges_with_dup = copy.deepcopy(hyperedges)
        edges_with_dup[2]["nodes"] = ["v0", "v1", "v4", "v1"]
        res_dup = multilevel_initialize_xy(nodes, edges_with_dup, seed=0)
        for e_in, e_out in zip(edges_with_dup, res_dup["hyperedges"]):
            self.assertEqual(Counter(e_in["nodes"]), Counter(e_out["nodes"]))
        val_dup = inspect_polygon_validity({"nodes": res_dup["nodes"], "hyperedges": res_dup["hyperedges"]})
        self.assertEqual(val_dup["pinched_or_degenerate"], 1)

    def test_marseille_and_dblp_tvcg_validity_and_0shared_reduction(self):
        for ds_name in ("marseille_fixed", "dblp_tvcg"):
            path = ROOT / "experiments" / "visnotes_revision_01" / "data" / f"{ds_name}.json"
            if not path.is_file():
                self.skipTest(f"{ds_name}.json not present")
            data = json.loads(path.read_text(encoding="utf-8-sig"))
            res = multilevel_initialize_xy(data["nodes"], data["hyperedges"], seed=0)
            out_payload = copy.deepcopy(data)
            out_payload["nodes"] = res["nodes"]
            out_payload["hyperedges"] = res["hyperedges"]

            # `assert_preserved` checks node IDs, edge IDs, and vertex sets
            assert_preserved(data, out_payload)
            ev = evaluate_layout_unified(out_payload, ref_payload=data, dataset_name=ds_name, method_id="multilevel_init")
            self.assertEqual(ev["verification"]["invalid_or_self_intersecting_faces"], 0)
            self.assertEqual(ev["verification"]["pinched_or_degenerate_faces"], 0)
            self.assertTrue(ev["verification"]["node_ids_preserved"])
            self.assertTrue(ev["verification"]["memberships_preserved"])

            if ds_name == "marseille_fixed":
                diag_in = diagnose_overlaps_and_bounds(data, clique_time_limit_s=0.3)
                diag_out = ev["bounds_diagnosis"]
                self.assertLess(
                    diag_out["xy_overlap_diagnosis"]["overlaps_0_shared"],
                    0.1 * diag_in["xy_overlap_diagnosis"]["overlaps_0_shared"],
                )

    def test_dblp_tpami_2020_fast_runtime_preservation_and_quality(self):
        path = ROOT / "experiments" / "visnotes_revision_01" / "data" / "dblp_tpami_2020.json"
        if not path.is_file():
            self.skipTest("dblp_tpami_2020.json not present")
        data = json.loads(path.read_text(encoding="utf-8-sig"))

        t0 = time.perf_counter()
        res = multilevel_initialize_xy(data["nodes"], data["hyperedges"], seed=0)
        elapsed = time.perf_counter() - t0

        self.assertLessEqual(
            elapsed,
            3.5,
            f"dblp_tpami_2020 multilevel init took {elapsed:.3f}s (> 3.5s load-tolerant ceiling; typical < 0.8s)",
        )
        out_payload = {"nodes": res["nodes"], "hyperedges": res["hyperedges"]}
        assert_preserved(data, out_payload)

        for e_in, e_out in zip(data["hyperedges"], out_payload["hyperedges"]):
            self.assertEqual(Counter(e_in["nodes"]), Counter(e_out["nodes"]))

        val = inspect_polygon_validity(out_payload)
        self.assertEqual(val["invalid_or_self_crossing"], 0)
        self.assertEqual(val["pinched_or_degenerate"], 0)
        self.assertGreater(len(res["diagnostics"]["hierarchy_levels_main"]), 2)
        # Significant 0-shared reduction compared to raw layout (~19859)
        self.assertLess(res["diagnostics"]["ov0_estimate"], 6000)

    def test_determinism_candidates_target_span_and_empty_input(self):
        path = ROOT / "experiments" / "visnotes_revision_01" / "data" / "marseille_fixed.json"
        if not path.is_file():
            self.skipTest("marseille_fixed.json not present")
        data = json.loads(path.read_text(encoding="utf-8-sig"))

        r1 = multilevel_initialize_xy(data["nodes"], data["hyperedges"], seed=7, target_span=12.5)
        r2 = multilevel_initialize_xy(data["nodes"], data["hyperedges"], seed=7, target_span=12.5)
        self.assertTrue(np.allclose(r1["xy"], r2["xy"], atol=1e-12))
        self.assertAlmostEqual(r1["diagnostics"]["span"], 12.5, places=3)

        rc = multilevel_initialize_xy(
            data["nodes"],
            data["hyperedges"],
            seed=0,
            return_candidates=True,
            n_candidates=2,
        )
        self.assertEqual(len(rc["candidates"]), 2)
        best_ov0 = min(c["ov0_estimate"] for c in rc["candidates"])
        self.assertEqual(rc["diagnostics"]["ov0_estimate"], best_ov0)

        # Wrapper and empty input
        empty_res = multilevel_initialize_payload({"nodes": [], "hyperedges": []})
        self.assertEqual(empty_res["nodes"], [])
        self.assertEqual(empty_res["hyperedges"], [])


if __name__ == "__main__":
    unittest.main()
