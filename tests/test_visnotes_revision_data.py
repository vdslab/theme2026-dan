"""Comprehensive integrity, geometry, and SHA-256 manifest tests for VisNotes revision 01 data."""

from __future__ import annotations

import json
import math
from pathlib import Path
import tempfile
import unittest

from experiments.tree_optimization_comparison_01.review_results import file_hash, make_geometry, overlap_pairs, read_json
from experiments.visnotes_metrics import overlap_bounds, projection_metrics
from experiments.visnotes_revision_01.data.build_all import AUXILIARY_FILENAMES, DATASET_FILENAMES, build_all
from experiments.visnotes_revision_01.data.clean_masuta import (
    ALLOWED_NON_ASCII,
    DATE_PATTERN,
    META_ROWS,
    load_healthy_anchors,
)
from experiments.visnotes_revision_01.data.extract_organ_subgraphs import ORGAN_RULES, classify_vertices
from experiments.visnotes_revision_01.data.prepare_public_benchmarks import connected_components, strip_layout_to_input
from solve_layers_compact import Config as CompactConfig, solve as solve_compact
from solve_polygon_layout import PolygonProblem, measure

REPO_ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = REPO_ROOT / "experiments" / "visnotes_revision_01" / "data"
MEASURE_DIR = REPO_ROOT / "results" / "experiments" / "visnotes_agenda_a_01" / "measure-01"
REG = 1e-5


def _simple_ring_non_crossing(points: list[tuple[float, float]]) -> bool:
    """Match viewer_visnotes.js simpleRing() check after consecutive dedup."""
    ring: list[tuple[float, float]] = []
    for pt in points:
        if not ring or ring[-1] != pt:
            ring.append(pt)
    if len(ring) > 1 and ring[-1] == ring[0]:
        ring.pop()
    size = len(ring)
    if size < 3:
        return True

    def orient(a, b, c):
        return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])

    def crossing(a, b, c, d):
        if (
            max(a[0], b[0]) < min(c[0], d[0])
            or max(c[0], d[0]) < min(a[0], b[0])
            or max(a[1], b[1]) < min(c[1], d[1])
            or max(c[1], d[1]) < min(a[1], b[1])
        ):
            return False
        return orient(a, b, c) * orient(a, b, d) <= 0 and orient(c, d, a) * orient(c, d, b) <= 0

    for i in range(size):
        for j in range(i + 2, size):
            if i == 0 and j == size - 1:
                continue
            if crossing(ring[i], ring[(i + 1) % size], ring[j], ring[(j + 1) % size]):
                return False
    return True


class VisNotesRevisionDataTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.manifest = read_json(DATA_DIR / "manifest.json")
        cls.cleaned = read_json(DATA_DIR / "cleaned_masuta.json")
        cls.cleaning_log = read_json(DATA_DIR / "masuta_cleaning_log.json")
        cls.meta_rows = read_json(DATA_DIR / "masuta_meta_rows.json")
        cls.organ_summary = read_json(DATA_DIR / "organ_subgraphs_summary.json")
        cls.public_summary = read_json(DATA_DIR / "public_benchmarks_summary.json")
        cls.sep_log = read_json(DATA_DIR / "masuta_collision_separation_log.json")
        cls.hgpolyvis_summary = read_json(DATA_DIR / "hgpolyvis_benchmarks_summary.json")

    def test_manifest_hashes_and_recalculated_geometry_match(self) -> None:
        self.assertEqual(self.manifest["regularization"], REG)
        expected_sources = {
            "masuta.csv": REPO_ROOT / "masuta.csv",
            "original.txt": REPO_ROOT / "original.txt",
            "original.json": REPO_ROOT / "original.json",
            "measure-01/provenance-public.json": MEASURE_DIR / "provenance-public.json",
        }
        for key, path in expected_sources.items():
            self.assertEqual(self.manifest["source_inputs_sha256"][key], file_hash(path))

        self.assertEqual(set(self.manifest["datasets"]), set(DATASET_FILENAMES))
        self.assertEqual(set(self.manifest["artifacts"]), set(AUXILIARY_FILENAMES))

        for name in AUXILIARY_FILENAMES:
            entry = self.manifest["artifacts"][name]
            self.assertEqual(entry["sha256"], file_hash(DATA_DIR / name))

        for name in DATASET_FILENAMES:
            path = DATA_DIR / name
            entry = self.manifest["datasets"][name]
            data = read_json(path)
            geometry = make_geometry(path, REG)
            problem = PolygonProblem(data)
            shape = measure(problem, problem.initial, reorder=False)
            bounds = overlap_bounds(geometry.size, geometry.overlaps)

            self.assertEqual(entry["sha256"], geometry.hashes["input_sha256"])
            self.assertEqual(entry["problem_signature"], geometry.hashes["problem_signature"])
            self.assertEqual(entry["overlaps_sha256"], geometry.hashes["overlaps_sha256"])
            self.assertEqual(entry["vertex_count"], len(data["nodes"]))
            self.assertEqual(entry["hyperedge_count"], len(data["hyperedges"]))
            self.assertEqual(entry["shape_metrics"], shape)
            self.assertEqual(entry["overlap_bounds"], bounds)

    def test_all_datasets_schema_uniqueness_and_geometry_validity(self) -> None:
        for name in DATASET_FILENAMES:
            data = read_json(DATA_DIR / name)
            nodes = data["nodes"]
            edges = data["hyperedges"]
            self.assertTrue(nodes, f"{name}: empty nodes")
            self.assertTrue(edges, f"{name}: empty hyperedges")

            node_ids = [n["id"] for n in nodes]
            node_labels = [n["label"] for n in nodes]
            self.assertEqual(len(node_ids), len(set(node_ids)), f"{name}: duplicate vertex IDs")
            self.assertEqual(len(node_labels), len(set(node_labels)), f"{name}: duplicate vertex labels")
            self.assertEqual(
                len(node_labels),
                len({lbl.lower() for lbl in node_labels}),
                f"{name}: case-insensitive duplicate vertex labels",
            )

            xy_by_id = {}
            coords = []
            for node in nodes:
                self.assertTrue(math.isfinite(node["x"]) and math.isfinite(node["y"]), f"{name}: non-finite xy")
                xy = (node["x"], node["y"])
                xy_by_id[node["id"]] = xy
                coords.append(xy)

            if name == "cleaned_masuta.json":
                # Exactly one pre-existing anchor pair shares a grid point in original.json.
                coord_groups = {}
                for node in nodes:
                    coord_groups.setdefault((node["x"], node["y"]), []).append(node["label"])
                collisions = [sorted(grp) for grp in coord_groups.values() if len(grp) > 1]
                self.assertEqual(collisions, [["Basal cell carcinoma", "Basaloid-squamous carcinoma"]])
            else:
                self.assertEqual(len(coords), len(set(coords)), f"{name}: duplicate XY coordinates")

            edge_ids = [e["id"] for e in edges]
            self.assertEqual(len(edge_ids), len(set(edge_ids)), f"{name}: duplicate edge IDs")
            if name == "cleaned_masuta.json" or name.startswith("organ_"):
                # Cleaned masuta markers and organ subgraphs must have unique labels (case-insensitive).
                edge_labels = [e["label"] for e in edges]
                self.assertEqual(len(edge_labels), len(set(edge_labels)), f"{name}: duplicate edge labels")
                self.assertEqual(
                    len(edge_labels),
                    len({lbl.lower() for lbl in edge_labels}),
                    f"{name}: case-insensitive duplicate edge labels",
                )

            for edge in edges:
                self.assertNotIn("layer", edge, f"{name}: layer must not be present in input JSON")
                members = edge["nodes"]
                self.assertTrue(members, f"{name}: empty hyperedge")
                self.assertEqual(len(members), len(set(members)), f"{name}: duplicate membership in edge {edge['id']}")
                self.assertTrue(set(members) <= set(xy_by_id), f"{name}: unknown vertex reference")
                if len(members) >= 3:
                    pts = [xy_by_id[nid] for nid in members]
                    self.assertTrue(_simple_ring_non_crossing(pts), f"{name}: crossing boundary on edge {edge['id']}")

            problem = PolygonProblem(data)
            shape = measure(problem, problem.initial, reorder=False)
            self.assertEqual(shape["invalid_faces"], 0, f"{name}: invalid polygons")
            self.assertEqual(shape["degenerate_faces"], 0, f"{name}: degenerate zero-area polygons")

    def test_masuta_cleaning_rules_anchors_and_determinism(self) -> None:
        self.assertEqual(self.meta_rows["separated_row_count"], 4)
        self.assertEqual([r["source_row"] for r in self.meta_rows["records"]], sorted(META_ROWS))

        stats = self.cleaning_log["summary_stats"]
        self.assertEqual(stats["vertex_count"], 454)
        self.assertEqual(stats["hyperedge_count"], 375)
        self.assertEqual(stats["polygon_count"], 159)
        self.assertEqual(stats["binary_count"], 61)
        self.assertEqual(stats["unary_count"], 155)
        self.assertEqual(stats["max_polygon_hub"], {"label": "Clear cell carcinoma", "degree": 24})

        edge_by_label = {e["label"]: e for e in self.cleaned["hyperedges"]}
        node_by_id = {n["id"]: n for n in self.cleaned["nodes"]}
        node_by_label = {n["label"]: n for n in self.cleaned["nodes"]}

        # Verify specific repairs and merges.
        self.assertIn("OCT-4", edge_by_label)
        self.assertNotIn("4-Oct", edge_by_label)
        for expected_edge in (
            "Factor Ⅷ",
            "Collagen Ⅳ",
            "FUS/EWSR1::DDIT3",
            "FOS/FOSB fusion",
            "SS18::SSX1",
            "Ki67",
            "Pancytokeratin",
            "Neuroendocrine markers",
        ):
            self.assertIn(expected_edge, edge_by_label)
        for old_edge in ("ki67", "Pancytokerain", "Neuroendocline markers"):
            self.assertNotIn(old_edge, edge_by_label)
        self.assertEqual(len(edge_by_label["Ki67"]["nodes"]), 33)
        self.assertEqual(len(edge_by_label["Pancytokeratin"]["nodes"]), 7)
        pax5_members = {node_by_id[nid]["label"] for nid in edge_by_label["PAX5"]["nodes"]}
        self.assertEqual(pax5_members, {"Plasmacytoma", "Classical Hodgkin lymphoma"})
        self.assertIn("Clear cell carcinoma", node_by_label)
        self.assertNotIn("Clrear cell carcinoma", node_by_label)
        self.assertIn("Calcifying aponeurotic fibroma (CAF)", node_by_label)

        # Ensure no residual mojibake or Excel date strings in cleaned labels.
        for txt in [*edge_by_label, *node_by_label]:
            self.assertNotIn("?", txt)
            self.assertIsNone(DATE_PATTERN.search(txt))
            bad = [ch for ch in txt if ord(ch) > 127 and ch not in ALLOWED_NON_ASCII]
            self.assertEqual(bad, [], f"Unexpected non-ASCII characters in {txt!r}")

        # Verify healthy anchors exact match and missing vertices separation.
        healthy_xy, _ = load_healthy_anchors(REPO_ROOT / "original.txt", REPO_ROOT / "original.json")
        anchored_count = 0
        missing_count = 0
        for node in self.cleaned["nodes"]:
            lbl = node["label"]
            if lbl in healthy_xy:
                anchored_count += 1
                self.assertEqual((node["x"], node["y"]), healthy_xy[lbl])
            else:
                missing_count += 1
        self.assertEqual(anchored_count, 407)
        self.assertEqual(missing_count, 47)
        self.assertGreaterEqual(self.cleaning_log["embedding"]["min_distance_involving_embedded_vertex"], 0.05)

        # Verify deterministic byte-identical rebuild into a temporary directory.
        with tempfile.TemporaryDirectory() as tmp:
            tmp_dir = Path(tmp)
            build_all(output_dir=tmp_dir)
            for name in DATASET_FILENAMES:
                self.assertEqual(file_hash(tmp_dir / name), file_hash(DATA_DIR / name), f"{name} is not deterministic")

    def test_organ_subgraphs_dictionaries_and_metrics(self) -> None:
        classified = classify_vertices(self.cleaned["nodes"])
        self.assertEqual(set(classified), set(ORGAN_RULES))
        cleaned_xy = {n["label"]: (n["x"], n["y"]) for n in self.cleaned["nodes"]}

        expected_counts = {
            "Hematolymphoid": (22, 24, 10, 10),
            "Urologic": (57, 31, 10, 10),
            "Gynecologic": (57, 41, 14, 14),
        }
        for organ, rule in ORGAN_RULES.items():
            sub_path = DATA_DIR / rule["filename"]
            sub = read_json(sub_path)
            info = self.organ_summary["organs"][organ]
            exp_v, exp_e, exp_lb, exp_ub = expected_counts[organ]

            self.assertEqual(len(sub["nodes"]), exp_v)
            self.assertEqual(len(sub["hyperedges"]), exp_e)
            self.assertEqual(info["overlap_bounds"]["clique_lower_bound"], exp_lb)
            self.assertEqual(info["overlap_bounds"]["dsatur_upper_bound"], exp_ub)
            self.assertEqual(info["overlap_bounds"]["chromatic_number"], exp_ub)

            for node in sub["nodes"]:
                self.assertIn(node["label"], classified[organ])
                self.assertEqual((node["x"], node["y"]), cleaned_xy[node["label"]])
            for edge in sub["hyperedges"]:
                self.assertGreaterEqual(len(edge["nodes"]), 3)

    def test_public_dblp_and_marseille_fixed_benchmarks(self) -> None:
        provenance = read_json(MEASURE_DIR / "provenance-public.json")
        expected_hashes = provenance["inputs_sha256"]

        for key, filename in (("dblp", "dblp_tvcg.json"), ("dblp-medium", "dblp_tpami.json")):
            path = DATA_DIR / filename
            self.assertEqual(file_hash(path), expected_hashes[key])
            archived_layout = read_json(MEASURE_DIR / key / "full" / "seed-0" / "layout.json")
            self.assertEqual(read_json(path), strip_layout_to_input(archived_layout))
            recomputed_overlaps = overlap_pairs(
                read_json(path)["nodes"],
                [e["nodes"] for e in read_json(path)["hyperedges"]],
            )
            self.assertEqual(list(recomputed_overlaps), [tuple(p) for p in archived_layout["overlaps"]])

        # Marseille relative shape preservation, overlap preservation, and 35-deg recovery.
        raw_layout = read_json(MEASURE_DIR / "marseille" / "full" / "seed-0" / "layout.json")
        fixed = read_json(DATA_DIR / "marseille_fixed.json")
        raw_input = strip_layout_to_input(raw_layout)
        comps = connected_components(raw_input)
        self.assertEqual(len(comps), 12)
        self.assertEqual(comps, connected_components(fixed))

        raw_xy = {n["id"]: (n["x"], n["y"]) for n in raw_input["nodes"]}
        fixed_xy = {n["id"]: (n["x"], n["y"]) for n in fixed["nodes"]}
        for comp in comps:
            for i in range(len(comp)):
                u = comp[i]
                for j in range(i + 1, len(comp)):
                    v = comp[j]
                    d_raw = math.hypot(raw_xy[u][0] - raw_xy[v][0], raw_xy[u][1] - raw_xy[v][1])
                    d_fix = math.hypot(fixed_xy[u][0] - fixed_xy[v][0], fixed_xy[u][1] - fixed_xy[v][1])
                    self.assertAlmostEqual(d_raw, d_fix, places=10)

        fixed_overlaps = overlap_pairs(fixed["nodes"], [e["nodes"] for e in fixed["hyperedges"]])
        self.assertEqual(list(fixed_overlaps), [tuple(p) for p in raw_layout["overlaps"]])

        marseille_info = self.public_summary["datasets"]["marseille_fixed.json"]
        self.assertLessEqual(marseille_info["aspect_ratio_xy"], 2.0)

        seed0_layers = [e["layer"] for e in raw_layout["hyperedges"]]
        geom_before = make_geometry(MEASURE_DIR / "marseille" / "full" / "seed-0" / "layout.json", REG)
        geom_after = make_geometry(DATA_DIR / "marseille_fixed.json", REG)
        pm_before = projection_metrics(geom_before, seed0_layers, azimuth=45.0, elevation=35.0)
        pm_after = projection_metrics(geom_after, seed0_layers, azimuth=45.0, elevation=35.0)
        self.assertEqual(pm_before["overdraw_pixel_count"], 0)
        self.assertGreater(pm_after["overdraw_pixel_count"], 0)

    def test_separated_cleaned_masuta_and_hgpolyvis_benchmarks(self) -> None:
        separated = read_json(DATA_DIR / "cleaned_masuta_separated.json")
        self.assertEqual(self.sep_log["clusters_separated"], 1)
        self.assertEqual(self.sep_log["before_minimum_node_distance"], 0.0)
        self.assertGreater(self.sep_log["after_minimum_node_distance"], 0.0)
        self.assertTrue(self.sep_log["overlap_graph_c_invariant"])
        self.assertEqual(self.sep_log["added_nonmember_containments"], 0)
        self.assertEqual(
            overlap_pairs(self.cleaned["nodes"], [e["nodes"] for e in self.cleaned["hyperedges"]]),
            overlap_pairs(separated["nodes"], [e["nodes"] for e in separated["hyperedges"]]),
        )
        sep_prob = PolygonProblem(separated)
        sep_shape = measure(sep_prob, sep_prob.initial, reorder=False)
        self.assertGreater(sep_shape["minimum_node_distance"], 0.0)

        expected_hg = {
            "dblp_tor_2020.json": (527, 232, 28, 3, 3),
            "dblp_thms_2023.json": (1754, 635, 1164, 17, 17),
            "dblp_tpami_2020.json": (2054, 947, 21127, 45, 46),
        }
        for filename, (exp_v, exp_e, exp_ov, exp_lb, exp_ub) in expected_hg.items():
            ds = read_json(DATA_DIR / filename)
            info = self.hgpolyvis_summary["datasets"][filename]
            self.assertEqual(len(ds["nodes"]), exp_v)
            self.assertEqual(len(ds["hyperedges"]), exp_e)
            self.assertEqual(info["overlap_bounds"]["overlap_count"], exp_ov)
            self.assertEqual(info["overlap_bounds"]["clique_lower_bound"], exp_lb)
            self.assertEqual(info["overlap_bounds"]["dsatur_upper_bound"], exp_ub)
            self.assertGreater(info["strtree_benchmark"]["strtree_seconds"], 0.0)
            self.assertEqual(info["strtree_benchmark"]["overlap_count"], exp_ov)
            self.assertEqual(info["raw_source_sha256"], file_hash(REPO_ROOT / info["raw_source_file"]))

    def test_solver_smoke_on_cleaned_and_fixed_inputs(self) -> None:
        for filename in ("organ_hematolymphoid.json", "marseille_fixed.json"):
            data = read_json(DATA_DIR / filename)
            layout, report = solve_compact(data, CompactConfig(method="dsatur"))
            self.assertEqual(report["metrics"]["overlap_violation_count"], 0, filename)
            self.assertEqual(len(layout["hyperedges"]), len(data["hyperedges"]), filename)


if __name__ == "__main__":
    unittest.main()
