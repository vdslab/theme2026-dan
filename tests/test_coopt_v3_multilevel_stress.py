"""Unit and integration tests for Stage 2 `multilevel_init_v2` and `stress_majorization_25d`."""

from __future__ import annotations

from collections import Counter
import json
import math
from pathlib import Path
import sys
import time
import unittest

import numpy as np
import shapely
from shapely import STRtree
from shapely.geometry import Polygon

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from experiments.coopt_v3_01.multilevel_init_v2 import (
    _compute_geometry_metrics,
    _fast_overlap_and_dsatur,
    diagnose_regime_and_gate,
    multilevel_init_v2,
)
from experiments.coopt_v3_01.stress_majorization_25d import (
    StressMajorization25DConfig,
    layer_aware_stress_majorization,
)
from experiments.visnotes_c2_repair_01.local_repair import simple_ring_non_crossing


REVISION_DATA_DIR = REPO_ROOT / "experiments" / "visnotes_revision_01" / "data"
AB_DATA_DIR = REPO_ROOT / "results" / "experiments" / "visnotes_ab_comparison_01" / "data"


def _load_dataset(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def _assert_membership_preserved(src: dict, dst: dict) -> None:
    src_nids = [n["id"] for n in src["nodes"]]
    dst_nids = [n["id"] for n in dst["nodes"]]
    if src_nids != dst_nids:
        raise AssertionError("Node ID list mismatch")
    src_eids = [e["id"] for e in src["hyperedges"]]
    dst_eids = [e["id"] for e in dst["hyperedges"]]
    if src_eids != dst_eids:
        raise AssertionError("Hyperedge ID list mismatch")
    for se, de in zip(src["hyperedges"], dst["hyperedges"]):
        if Counter(se["nodes"]) != Counter(de["nodes"]):
            raise AssertionError(f"Membership multiset changed for edge {se['id']}")


def _independent_shapely_audit(xy: np.ndarray, members: list[np.ndarray]) -> dict:
    """Independent Shapely STRtree audit of validity, fill, and 0-shared overlaps."""
    face_ids = [i for i, m in enumerate(members) if len(m) >= 3]
    lo = xy.min(axis=0)
    hi = xy.max(axis=0)
    w = float(hi[0] - lo[0])
    h = float(hi[1] - lo[1])
    span = max(w, h, 1.0)
    bbox_area = max(w * h, 1e-12)
    area_tol = max(1e-18, min(1e-9, 1e-12 * span * span))
    min_area = max(1e-18, min(1e-10, 1e-11 * span * span))

    invalid = 0
    non_simple = 0
    polys: list[Polygon] = []
    valid_fids: list[int] = []
    face_sets = [set(m.tolist()) for m in members]
    sum_area = 0.0

    for fi in face_ids:
        pts = xy[members[fi]]
        if len(pts) >= 4 and not simple_ring_non_crossing(pts):
            non_simple += 1
        poly = Polygon(pts)
        if (not poly.is_valid) or poly.is_empty or poly.area <= min_area:
            invalid += 1
        else:
            polys.append(poly)
            valid_fids.append(fi)
            sum_area += float(poly.area)

    ov0 = 0
    if len(polys) >= 2:
        arr = np.asarray(polys, dtype=object)
        left, right = STRtree(arr).query(arr, predicate="intersects")
        keep = left < right
        left, right = left[keep], right[keep]
        if len(left):
            dis_mask = np.array(
                [not (face_sets[valid_fids[int(l_i)]] & face_sets[valid_fids[int(r_i)]]) for l_i, r_i in zip(left, right)],
                dtype=bool,
            )
            dl = left[dis_mask]
            dr = right[dis_mask]
            if len(dl):
                areas = shapely.area(shapely.intersection(arr[dl], arr[dr]))
                ov0 = int(np.count_nonzero(areas > area_tol))

    return {
        "invalid_faces": invalid,
        "non_simple_faces": non_simple,
        "fill": sum_area / bbox_area if face_ids else 0.0,
        "ov0": ov0,
    }


def _run_init_v2_plus_stress(data: dict, seed: int = 0) -> dict:
    t0 = time.perf_counter()
    init_res = multilevel_init_v2(data, seed=seed)
    init_s = time.perf_counter() - t0

    xy = init_res["xy"]
    members = init_res["members"]
    face_ids = [i for i, m in enumerate(members) if len(m) >= 3]
    face_sets = [set(m.tolist()) for m in members]
    geom0 = _compute_geometry_metrics(xy, members, face_ids)
    min_a = max(1e-18, min(1e-10, 1e-11 * geom0["span"] * geom0["span"]))
    ov_pre = _fast_overlap_and_dsatur(xy, members, face_ids, face_sets, min_a)
    layers_all = np.zeros(len(members), dtype=np.int32)
    for loc_i, fi in enumerate(face_ids):
        layers_all[fi] = ov_pre["layers_local"][loc_i]

    t1 = time.perf_counter()
    stress_res = layer_aware_stress_majorization(xy, members, layers_all)
    stress_s = time.perf_counter() - t1

    final_xy = stress_res["coords"]
    final_faces = stress_res["faces"]
    nodes = init_res["nodes"]
    out_nodes = [{**n, "x": float(final_xy[i, 0]), "y": float(final_xy[i, 1])} for i, n in enumerate(nodes)]
    out_edges = []
    for ei, edge in enumerate(data["hyperedges"]):
        if len(final_faces[ei]) < 3:
            out_edges.append({**edge, "nodes": list(edge["nodes"])})
        else:
            ordered_ids = [nodes[int(u)]["id"] for u in final_faces[ei]]
            if len(edge["nodes"]) == len(ordered_ids):
                new_list = ordered_ids
            else:
                cnts = Counter(edge["nodes"])
                new_list = []
                for nid in ordered_ids:
                    new_list.extend([nid] * cnts[nid])
            out_edges.append({**edge, "nodes": new_list})

    return {
        "init_res": init_res,
        "stress_res": stress_res,
        "final_xy": final_xy,
        "final_faces": final_faces,
        "final_payload": {"nodes": out_nodes, "hyperedges": out_edges},
        "init_s": init_s,
        "stress_s": stress_s,
        "total_s": init_s + stress_s,
    }


class TestCooptV3MultilevelStress(unittest.TestCase):
    def test_r1_gate_preserves_input_xy_on_sparse_benchmarks(self) -> None:
        for fname in ("dblp_tpami.json", "dblp_tor_2020.json"):
            path = REVISION_DATA_DIR / fname
            self.assertTrue(path.is_file(), f"Missing dataset: {path}")
            data = _load_dataset(path)
            xy_in = np.array([[float(n["x"]), float(n["y"])] for n in data["nodes"]], dtype=float)

            gate = diagnose_regime_and_gate(data)
            self.assertEqual(gate["regime"], "R1", f"{fname} should be classified as R1")
            self.assertEqual(gate["gate_action"], "skip_keep_input")
            self.assertTrue(gate["skip_from_scratch"])

            res = multilevel_init_v2(data, seed=0)
            diag = res["diagnostics"]
            for key in ("regime", "gate_action", "fill", "ov0_before", "ov0_after", "init_s"):
                self.assertIn(key, diag)
            self.assertEqual(diag["regime"], "R1")
            self.assertEqual(diag["gate_action"], "skip_keep_input")
            self.assertEqual(diag["ov0_before"], diag["ov0_after"])
            self.assertTrue(np.array_equal(res["xy"], xy_in), f"R1 gate modified XY on {fname}")
            _assert_membership_preserved(data, res["payload"])

    def test_synthetic_enclosure_escape_stress_majorization(self) -> None:
        # 12-vertex giant polygon centered at (0, 0) enclosing a disjoint 3-vertex small triangle on the same layer
        k_big = 12
        ang_big = np.linspace(0.0, 2.0 * math.pi, k_big, endpoint=False)
        pts_big = np.column_stack((3.0 * np.cos(ang_big), 3.0 * np.sin(ang_big)))

        ang_sm = np.linspace(0.0, 2.0 * math.pi, 3, endpoint=False)
        pts_sm = np.column_stack((0.45 * np.cos(ang_sm) + 0.15, 0.45 * np.sin(ang_sm) + 0.10))

        coords = np.vstack((pts_big, pts_sm))
        faces = [list(range(k_big)), [k_big, k_big + 1, k_big + 2]]
        layers = [0, 0]

        cfg = StressMajorization25DConfig(max_iters=24, damping_vertex=0.20, damping_center=0.10)
        res = layer_aware_stress_majorization(coords, faces, layers, config=cfg)
        diag = res["diagnostics"]

        self.assertTrue(res["accepted"])
        self.assertGreaterEqual(diag["enclosed_pairs_detected"], 1)
        self.assertEqual(diag["ov0_before"], 1)
        self.assertEqual(diag["ov0_after"], 0)
        self.assertEqual(diag["invalid_faces_after"], 0)

        audit = _independent_shapely_audit(res["coords"], res["faces"])
        self.assertEqual(audit["invalid_faces"], 0)
        self.assertEqual(audit["ov0"], 0)

    def test_stress_majorization_handles_shared_layers_and_validity(self) -> None:
        # Two >=3-shared faces on different layers + one disjoint face overlapping on same layer
        coords = np.array(
            [
                [0.0, 0.0],
                [2.0, 0.0],
                [2.0, 2.0],
                [0.0, 2.0],
                [1.0, 3.0],
                [0.4, 0.4],
                [1.6, 0.4],
                [1.0, 1.4],
            ],
            dtype=float,
        )
        faces = [
            [0, 1, 2, 3],
            [0, 1, 2, 4],  # shares 3 vertices with face 0 (different layer)
            [5, 6, 7],     # 0-shared with faces 0 and 1 (same layer as face 0)
        ]
        layers = [0, 2, 0]
        res = layer_aware_stress_majorization(coords, faces, layers)
        self.assertEqual(res["diagnostics"]["invalid_faces_after"], 0)
        self.assertLessEqual(res["diagnostics"]["ov0_after"], res["diagnostics"]["ov0_before"])
        audit = _independent_shapely_audit(res["coords"], res["faces"])
        self.assertEqual(audit["invalid_faces"], 0)
        self.assertEqual(audit["non_simple_faces"], 0)

    def test_masuta_datasets_valid_fill_and_ov0_reduction(self) -> None:
        cases = [
            ("cleaned_masuta_separated", REVISION_DATA_DIR / "cleaned_masuta_separated.json"),
            ("masuta_from_csv", AB_DATA_DIR / "masuta_from_csv.json"),
        ]
        for name, path in cases:
            self.assertTrue(path.is_file(), f"Missing dataset: {path}")
            data = _load_dataset(path)
            out = _run_init_v2_plus_stress(data, seed=0)
            init_d = out["init_res"]["diagnostics"]

            self.assertEqual(init_d["regime"], "R4", f"{name} expected R4")
            self.assertEqual(init_d["gate_action"], "run_multilevel")
            self.assertEqual(init_d["invalid_faces_after_repair"], 0)
            self.assertEqual(out["stress_res"]["diagnostics"]["invalid_faces_after"], 0)

            _assert_membership_preserved(data, out["init_res"]["payload"])
            _assert_membership_preserved(data, out["final_payload"])

            audit_final = _independent_shapely_audit(out["final_xy"], out["final_faces"])
            self.assertEqual(audit_final["invalid_faces"], 0, f"{name}: invalid Shapely faces found")
            self.assertEqual(audit_final["non_simple_faces"], 0, f"{name}: self-crossing faces found")
            self.assertLessEqual(audit_final["fill"], 2.5, f"{name}: fill={audit_final['fill']:.3f} > 2.5")
            self.assertLess(
                audit_final["ov0"],
                init_d["ov0_before"],
                f"{name}: ov0 did not decrease ({init_d['ov0_before']} -> {audit_final['ov0']})",
            )

    def test_tpami_2020_and_marseille_fast_valid_and_ov0_reduction(self) -> None:
        cases = [
            ("marseille_fixed", REVISION_DATA_DIR / "marseille_fixed.json", 0.05, 3.0),
            ("dblp_tpami_2020", REVISION_DATA_DIR / "dblp_tpami_2020.json", 0.25, 4.5),
        ]
        for name, path, max_ratio, max_time_s in cases:
            self.assertTrue(path.is_file(), f"Missing dataset: {path}")
            data = _load_dataset(path)
            out = _run_init_v2_plus_stress(data, seed=0)
            init_d = out["init_res"]["diagnostics"]

            self.assertEqual(init_d["regime"], "R3", f"{name} expected R3")
            self.assertEqual(init_d["gate_action"], "run_multilevel")
            self.assertLess(out["total_s"], max_time_s, f"{name}: total_s={out['total_s']:.3f}s >= {max_time_s}s")

            _assert_membership_preserved(data, out["init_res"]["payload"])
            _assert_membership_preserved(data, out["final_payload"])

            audit_final = _independent_shapely_audit(out["final_xy"], out["final_faces"])
            self.assertEqual(audit_final["invalid_faces"], 0, f"{name}: invalid Shapely faces found")
            self.assertEqual(audit_final["non_simple_faces"], 0, f"{name}: self-crossing faces found")
            self.assertLess(
                audit_final["ov0"],
                int(init_d["ov0_before"] * max_ratio),
                f"{name}: insufficient 0-shared reduction ({init_d['ov0_before']} -> {audit_final['ov0']})",
            )

    def test_determinism_and_edge_cases(self) -> None:
        # Empty payload
        empty = {"nodes": [], "hyperedges": []}
        res_empty = multilevel_init_v2(empty, seed=0)
        self.assertEqual(res_empty["nodes"], [])
        self.assertEqual(res_empty["diagnostics"]["gate_action"], "skip_keep_input")

        # Duplicate node ID multiplicity + 2-vertex hyperedge preservation + determinism
        toy = {
            "nodes": [
                {"id": "a", "x": 0.0, "y": 0.0},
                {"id": "b", "x": 1.0, "y": 0.0},
                {"id": "c", "x": 0.5, "y": 0.8},
                {"id": "d", "x": 0.2, "y": 0.1},
                {"id": "e", "x": 0.9, "y": 0.1},
                {"id": "f", "x": 0.5, "y": 0.7},
                {"id": "g", "x": 0.3, "y": 0.2},
            ],
            "hyperedges": [
                {"id": "e0", "nodes": ["a", "b", "c", "a"]},
                {"id": "e1", "nodes": ["d", "e", "f"]},
                {"id": "e2", "nodes": ["c", "g"]},
            ],
        }
        r1 = multilevel_init_v2(toy, seed=42)
        r2 = multilevel_init_v2(toy, seed=42)
        self.assertTrue(np.allclose(r1["xy"], r2["xy"], atol=1e-12))
        _assert_membership_preserved(toy, r1["payload"])
        audit = _independent_shapely_audit(r1["xy"], r1["members"])
        self.assertEqual(audit["invalid_faces"], 0)


if __name__ == "__main__":
    unittest.main()
