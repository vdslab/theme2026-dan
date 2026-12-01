from itertools import combinations, product
from time import monotonic
from types import SimpleNamespace
import unittest

import numpy as np
from shapely.geometry import box

from experiments.visnotes_agenda_b_01.coloring import exact_coloring
from experiments.visnotes_agenda_b_01.geometry import (
    containment, face_records, guarded_smooth, same_layer_collision,
)
from experiments.visnotes_polygon_trace_01.shape_experiment import smooth


class ColoringTests(unittest.TestCase):
    def test_every_four_vertex_graph_against_enumeration(self):
        pairs = tuple(combinations(range(4), 2))
        for present in product((False, True), repeat=len(pairs)):
            overlaps = [pair for pair, include in zip(pairs, present) if include]
            clique = overlaps[0] if overlaps else (0,)
            for k in (1, 2, 3):
                wanted = any(all(color[a] != color[b] for a, b in overlaps)
                             for color in product(range(k), repeat=4))
                result = exact_coloring(4, overlaps, k, clique, [0, 1, 2, 3], monotonic() + 1)
                self.assertEqual(result["status"], "feasible" if wanted else "infeasible")
                if wanted:
                    color = result["levels"]
                    self.assertTrue(all(0 <= c < k for c in color))
                    self.assertTrue(all(color[a] != color[b] for a, b in overlaps))

    def test_timeout_cannot_be_reported_as_infeasible(self):
        result = exact_coloring(3, [(0, 1), (1, 2)], 2, (0, 1), [0, 1, 0], monotonic() - 1)
        self.assertEqual(result["status"], "time_limit")


class GeometryTests(unittest.TestCase):
    def test_same_layer_counts_only_positive_area_above_threshold(self):
        faces = {1: SimpleNamespace(polygon=box(0, 0, 1, 1)),
                 2: SimpleNamespace(polygon=box(1, 0, 2, 1))}
        peers = {1: (2,), 2: (1,)}
        for displacement, outcome in ((0, None), (5e-10, None), (2e-9, (1, 2))):
            candidate = {1: SimpleNamespace(polygon=box(0, 0, 1 + displacement, 1))}
            self.assertEqual(same_layer_collision(faces, candidate, peers), outcome)
        self.assertIsNone(same_layer_collision(faces, candidate, {1: (), 2: ()}))

    def test_both_changed_polygons_must_be_used(self):
        shape = lambda polygon: SimpleNamespace(polygon=polygon)
        faces = {1: shape(box(0, 0, 1, 1)), 2: shape(box(3, 0, 4, 1))}
        trial = {2: shape(box(1.8, 0, 2.2, 1)), 1: shape(box(1.5, 0, 2, 1))}
        self.assertEqual(same_layer_collision(faces, trial, {1: (2,), 2: (1,)}), (1, 2))

    def test_smoothing_matches_conventional_with_no_same_layer_peers(self):
        xy = {i: np.array(point) for i, point in enumerate(((0., 0.), (.05, 1.), (.1, 0.)))}
        edges = {5: [0, 1, 1, 2], 7: [2, 1], 9: []}
        usual, expected = smooth(xy, edges)
        guarded, actual = guarded_smooth(xy, edges, {5: 0, 7: 1, 9: 2}, monotonic() + 1)
        self.assertTrue(actual["moves"])
        self.assertEqual(expected["moves"], actual["moves"])
        self.assertTrue(all(np.array_equal(guarded[key], usual[key]) for key in xy))

    def test_strict_interior_ignores_boundary_and_member(self):
        xy = dict(enumerate(((0, 0), (2, 0), (0, 2), (.2, .2), (1, 1), (3, 2))))
        edges = {8: [0, 1, 2]}
        faces, invalid = face_records(xy, edges)
        self.assertEqual(invalid, [])
        self.assertEqual(containment(xy, edges, faces), {(8, 3)})

    def test_positive_area_face_with_coincident_xy_keeps_archival_denominator(self):
        xy = dict(enumerate(((0, 0), (0, 0), (1, 0), (0, 1), (.1, .1))))
        edges = {4: [0, 1, 2, 3]}
        faces, invalid = face_records(xy, edges)
        self.assertEqual(invalid, [])
        self.assertEqual(faces[4][1]["coincident_xy_segments"], [(0, 1)])
        self.assertEqual(containment(xy, edges, faces), {(4, 4)})


if __name__ == "__main__":
    unittest.main()
