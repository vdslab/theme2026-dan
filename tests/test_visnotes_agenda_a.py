import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from experiments.visnotes_agenda_a_01.run_experiment import INPUTS, METHODS, SEEDS, plan
from experiments.visnotes_agenda_a_01.verify import gate_results, projected_views
from experiments.visnotes_common import REG, make_geometry
from experiments.visnotes_remaining_01.review_results import measured_layout


class AgendaATests(unittest.TestCase):
    def geometry(self):
        data = {
            "nodes": [{"id": index, "x": x, "y": y} for index, (x, y) in enumerate(
                ((0, 0), (2, 0), (0, 2), (0.5, 0.2), (2, 0.2), (0.5, 1.5)),
            )],
            "hyperedges": [
                {"id": 60, "nodes": [0, 1, 2]},
                {"id": 50, "nodes": [3, 4, 5]},
            ],
        }
        with TemporaryDirectory() as temp:
            path = Path(temp) / "input.json"
            path.write_text(json.dumps(data), encoding="utf-8")
            return make_geometry(path, REG)

    def test_projection_is_independent_of_height_from_overhead(self):
        geometry = self.geometry()
        cache = {}
        near = projected_views(geometry, (0, 1), 1, cache)
        far = projected_views(geometry, (0, 80), 80, cache)
        self.assertEqual(near["90"], far["90"])
        self.assertEqual(near["90"]["positive_area_overlap_pairs"], 1)
        self.assertEqual(far["90"]["projected_pillar_length_px"], 0)
        self.assertGreater(near["35"]["overdraw_pixel_count"], 0)
        self.assertEqual(far["35"]["overdraw_pixel_count"], 0)

    def test_independent_geometry_rejects_same_layer(self):
        geometry = self.geometry()
        placement = dict(
            geometry.data, overlaps=geometry.overlaps,
            hyperedges=[dict(edge, layer=0) for edge in geometry.data["hyperedges"]],
        )
        with self.assertRaisesRegex(ValueError, "overlap violations"):
            measured_layout(geometry, placement, continuous=False)

    def test_gate_chooses_minimum_layer_count_then_pillar_length(self):
        def row(condition, count, length, seed=None):
            return {
                "input": "dblp", "condition": condition, "seed": seed, "status": "verified",
                "metrics": {"used_layer_count": count, "pillar_length": length, "overlap_violation_count": 0},
                "vertex_spans": [[17, count - 1]],
            }

        records = [
            row("greedy-input", 4, 2), row("greedy-size", 3, 5), row("greedy-degree", 3, 4),
            *(row("full", 3, 3, seed) for seed in SEEDS),
        ]
        [result] = gate_results(records)["inputs"]
        self.assertEqual(result["baseline"], "greedy-degree")
        self.assertTrue(result["passes_quantitative_threshold"])
        records[-1]["metrics"]["used_layer_count"] = 4
        [result] = gate_results(records)["inputs"]
        self.assertFalse(result["passes_quantitative_threshold"])

    def test_plan_measures_exactly_five_each_and_one_per_continuous_solver(self):
        planned = plan(INPUTS, METHODS, SEEDS)
        self.assertEqual(len(planned), 111)
        self.assertEqual(
            {row["seed"] for row in planned if row["condition"] == "lp-l1"}, {None},
        )
        self.assertEqual(
            {row["seed"] for row in planned if row["condition"] == "no-kempe"}, set(SEEDS),
        )
