"""Unit tests for the VisNotes revision reading study (no leakage, truth, distance-hack, Latin square, analysis)."""

from __future__ import annotations

from collections import Counter
import json
from math import cos, radians, sin, sqrt
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from shapely import STRtree
from shapely.geometry import LineString, Point, Polygon

ROOT = Path(__file__).resolve().parents[1]
STUDY_DIR = ROOT / "experiments" / "visnotes_revision_01" / "study"
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
if str(STUDY_DIR) not in sys.path:
    sys.path.insert(0, str(STUDY_DIR))

from experiments.visnotes_revision_01.study import analyze_study as study_analysis
from solve_layers_tree import layout_metrics, prepare_problem


FORBIDDEN_ITEM_KEYS = {
    "truth", "answer", "correct", "correctIndices", "sharedVertex", "shared_vertex",
    "members", "decoys", "distractors", "degree", "span", "isShared", "overlapFraction",
}


def walk_keys(obj):
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield k
            yield from walk_keys(v)
    elif isinstance(obj, list):
        for elem in obj:
            yield from walk_keys(elem)


class TestVisNotesRevisionStudy(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.inputs = study_analysis.load_study_inputs()
        cls.items = cls.inputs["items"]
        cls.raw_dataset = json.loads((STUDY_DIR / "data" / "dblp_tvcg.json").read_text(encoding="utf-8"))

    def test_no_leakage_in_items_and_dataset(self):
        all_keys = set(walk_keys(self.items))
        leaked = all_keys & FORBIDDEN_ITEM_KEYS
        self.assertEqual(leaked, set(), f"Forbidden leak keys found in items.json: {leaked}")
        self.assertEqual(all_keys & {"label", "name", "title"}, set())
        # Ensure dataset vertices/edges contain numeric tuples only (no paper/author names)
        for v in self.raw_dataset["vertices"]:
            self.assertEqual(len(v), 3)
            self.assertIsInstance(v[0], int)
        for e in self.raw_dataset["edges"]:
            self.assertEqual(len(e), 4)
            self.assertIsInstance(e[0], int)
            self.assertIsInstance(e[1], int)
            self.assertIsInstance(e[2], int)
            self.assertIsInstance(e[3], list)

    def test_zero_overlap_violations_and_item_geometry(self):
        problem = prepare_problem(
            {
                "nodes": [{"id": v[0], "x": v[1], "y": v[2]} for v in self.raw_dataset["vertices"]],
                "hyperedges": [{"id": e[0], "nodes": e[3]} for e in self.raw_dataset["edges"]],
            },
            reg=1e-5,
        )
        prop_layers = [e[1] for e in self.raw_dataset["edges"]]
        ff_layers = [e[2] for e in self.raw_dataset["edges"]]
        self.assertEqual(layout_metrics(problem, prop_layers)["overlap_violation_count"], 0)
        self.assertEqual(layout_metrics(problem, ff_layers)["overlap_violation_count"], 0)

        points = self.inputs["points"]
        members = self.inputs["members"]
        rings = self.inputs["rings"]
        prop = self.inputs["prop_layers"]
        ff = self.inputs["ff_layers"]

        # Sharing items check
        sharing_main = self.items["sharing"]
        self.assertEqual(len(sharing_main), 16)
        truth_counts = Counter()
        seen_pairs = set()
        for row in sharing_main + self.items["practice"]["sharing"]:
            a, b = row["pair"]
            self.assertNotEqual(a, b)
            self.assertNotIn(frozenset((a, b)), seen_pairs)
            seen_pairs.add(frozenset((a, b)))
            self.assertEqual(len(row["context"]), 8)
            self.assertTrue(set(row["context"]).isdisjoint({a, b}))
            self.assertNotEqual(ff[a], ff[b])
            self.assertNotEqual(prop[a], prop[b])
            poly_a = Polygon([points[u] for u in rings[a]])
            poly_b = Polygon([points[u] for u in rings[b]])
            frac = poly_a.intersection(poly_b).area / min(poly_a.area, poly_b.area)
            self.assertGreaterEqual(frac, 0.10)
            common = members[a] & members[b]
            self.assertIn(len(common), (0, 1))
            if row in sharing_main:
                truth_counts[bool(common)] += 1
        self.assertEqual(truth_counts, {True: 8, False: 8})

        # Tracing items check + disjointness from sharing pairs
        tracing_main = self.items["tracing"]
        self.assertEqual(len(tracing_main), 8)
        sharing_edges = {e for r in sharing_main + self.items["practice"]["sharing"] for e in r["pair"]}
        deg_counts = Counter()
        for row in tracing_main + self.items["practice"]["tracing"]:
            v = row["vertex"]
            cands = row["candidates"]
            self.assertEqual(len(cands), 4)
            self.assertEqual(len(set(cands)), 4)
            self.assertTrue(set(cands).isdisjoint(sharing_edges))
            self.assertTrue(set(row["context"]).isdisjoint(set(cands)))
            incident = {eid for eid, vs in members.items() if v in vs}
            self.assertTrue(incident.issubset(set(cands)))
            self.assertIn(len(incident), (2, 3))
            self.assertGreaterEqual(len({ff[e] for e in incident}), 2)
            self.assertGreaterEqual(len({prop[e] for e in incident}), 2)
            if row in tracing_main:
                deg_counts[len(incident)] += 1
        self.assertEqual(deg_counts, {2: 4, 3: 4})

    def test_tracing_distance_hack_resistance(self):
        points = self.inputs["points"]
        members = self.inputs["members"]
        rings = self.inputs["rings"]
        prop = self.inputs["prop_layers"]
        ff = self.inputs["ff_layers"]

        nearest1_correct = 0
        thresh8_correct = 0
        thresh5_correct = 0
        intersect_correct = 0
        total_evals = 0

        for item in self.items["tracing"]:
            v = item["vertex"]
            cands = item["candidates"]
            truth_set = {eid for eid in cands if v in members[eid]}
            to_svg = study_analysis._make_25d_projector(self.inputs, cands)

            for cond, layers in (("first_fit_25d", ff), ("proposed_25d", prop)):
                total_evals += 1
                zs = [layers[eid] for eid in truth_set]
                pillar = LineString([to_svg(*points[v], min(zs)), to_svg(*points[v], max(zs))])

                vertex_dists = {}
                poly_dists = {}
                for eid in cands:
                    vertex_dists[eid] = min(
                        Point(to_svg(*points[u], layers[eid])).distance(pillar)
                        for u in members[eid]
                    )
                    poly_dists[eid] = Polygon([to_svg(*points[u], layers[eid]) for u in rings[eid]]).distance(pillar)

                # Confirm controlled close distractors exist under 7.5 SVG px
                decoy_min_dist = min(d for eid, d in vertex_dists.items() if eid not in truth_set)
                self.assertLessEqual(decoy_min_dist, 7.5, f"{item['id']} {cond} decoy too far: {decoy_min_dist}")

                # Heuristic 1: single nearest vertex to pillar
                best1 = {min(cands, key=lambda eid: vertex_dists[eid])}
                if best1 == truth_set:
                    nearest1_correct += 1
                # Heuristic 2: threshold <= 8.0 SVG px
                pick8 = {eid for eid in cands if vertex_dists[eid] <= 8.0}
                if pick8 == truth_set:
                    thresh8_correct += 1
                # Heuristic 3: threshold <= 5.0 SVG px
                pick5 = {eid for eid in cands if vertex_dists[eid] <= 5.0}
                if pick5 == truth_set:
                    thresh5_correct += 1
                # Heuristic 4: polygon intersects pillar
                pick_inter = {eid for eid in cands if poly_dists[eid] <= 1.0}
                if pick_inter == truth_set:
                    intersect_correct += 1

        self.assertEqual(nearest1_correct, 0)
        self.assertEqual(thresh8_correct, 0)
        self.assertLess(thresh5_correct, total_evals)
        self.assertLess(intersect_correct, total_evals)

    def test_latin_square_counterbalancing_and_js_parity(self):
        members = self.inputs["members"]
        schedules = [study_analysis.assign_trials(self.items, members, g) for g in range(4)]

        # Within-participant checks
        for g, sched in enumerate(schedules):
            self.assertEqual(len(sched), 24)
            self.assertEqual(len({row["id"] for row in sched}), 24)
            sh = sched[:16]
            tr = sched[16:]
            self.assertEqual(Counter(r["condition"] for r in sh), {c: 4 for c in study_analysis.SHARING_CONDITIONS})
            self.assertEqual(Counter(r["condition"] for r in tr), {c: 4 for c in study_analysis.TRACING_CONDITIONS})
            for cond in study_analysis.SHARING_CONDITIONS:
                truths = Counter(study_analysis.membership_truth(r["pair"], members) for r in sh if r["condition"] == cond)
                self.assertEqual(truths, {"shared": 2, "disjoint": 2}, f"Group {g} {cond} unbalanced")
            for cond in study_analysis.TRACING_CONDITIONS:
                degs = Counter(len(study_analysis.tracing_truth(r, members)) for r in tr if r["condition"] == cond)
                self.assertEqual(degs, {2: 2, 3: 2}, f"Group {g} {cond} unbalanced")

        # Across-group checks: every sharing item seen in all 4 conditions, every position balanced
        for item in self.items["sharing"]:
            conds = [next(r["condition"] for r in sched if r["id"] == item["id"]) for sched in schedules]
            self.assertEqual(set(conds), set(study_analysis.SHARING_CONDITIONS))
        for pos in range(16):
            conds = [sched[pos]["condition"] for sched in schedules]
            self.assertEqual(set(conds), set(study_analysis.SHARING_CONDITIONS))

        # Across-group tracing checks: every tracing item seen twice in each condition
        for item in self.items["tracing"]:
            conds = Counter(next(r["condition"] for r in sched if r["id"] == item["id"]) for sched in schedules)
            self.assertEqual(conds, {"first_fit_25d": 2, "proposed_25d": 2})

        # Verify exact parity with study_protocol.js via Node 20
        js_script = f"""
import {{ readFileSync }} from 'node:fs';
import {{ assignTrials, groupFromParticipantId, prepareStudyDataset }} from './experiments/visnotes_revision_01/study/study_protocol.js';
const items = JSON.parse(readFileSync('experiments/visnotes_revision_01/study/items.json', 'utf8'));
const raw = JSON.parse(readFileSync('experiments/visnotes_revision_01/study/data/dblp_tvcg.json', 'utf8'));
const data = prepareStudyDataset(raw);
const inc = new Map([...data.edges].map(([id, e]) => [id, e.members]));
const out = {{
  groups: [0, 1, 2, 3].map(g => assignTrials(items, inc, g).map(r => [r.id, r.task, r.condition])),
  ids: ['p01', 'p02', 'p03', 'p04'].map(groupFromParticipantId),
}};
console.log(JSON.stringify(out));
"""
        res = subprocess.run(
            ["node", "--input-type=module", "-e", js_script],
            cwd=ROOT,
            capture_output=True,
            text=True,
            check=True,
        )
        js_out = json.loads(res.stdout)
        self.assertEqual(js_out["ids"], [0, 1, 2, 3])
        for g in range(4):
            py_seq = [[r["id"], r["task"], r["condition"]] for r in schedules[g]]
            self.assertEqual(js_out["groups"][g], py_seq)

    def test_analyze_study_end_to_end(self):
        members = self.inputs["members"]
        synthetic_logs = []
        for g in range(4):
            sched = study_analysis.assign_trials(self.items, members, g)
            responses = []
            t0 = 1_765_000_000_000 + g * 1_000_000
            for idx, item in enumerate(sched):
                presented = t0 + idx * 15_000
                if item["task"] == "sharing":
                    ev = study_analysis.sharing_evidence_geometry(self.inputs, item, item["condition"])
                    truth = ev["truth"]
                    if idx == 0:
                        # Simulate false positive on disjoint or accurate shared with small click error
                        decision = "shared"
                        pt = ev["points"][0] if ev["points"] else [ev["regions"][0].representative_point().x, ev["regions"][0].representative_point().y]
                        click_pt = [pt[0] + 4.0, pt[1] + 3.0]  # 5 px <= 14 px tolerance
                        responses.append({
                            "trial": idx + 1, "key": item["id"], "task": "sharing", "condition": item["condition"],
                            "crowding": item["crowding"], "presentedAt": presented, "durationMs": 7200,
                            "widthCssPx": 760, "heightCssPx": 540, "decision": decision, "decisionStatus": "answered",
                            "decisionMs": 4200, "positionStatus": "answered", "positionMode": "point",
                            "clickPoint": click_pt, "positionMs": 3000,
                        })
                    elif idx == 1:
                        # Decision timeout
                        responses.append({
                            "trial": idx + 1, "key": item["id"], "task": "sharing", "condition": item["condition"],
                            "crowding": item["crowding"], "presentedAt": presented, "durationMs": 60000,
                            "widthCssPx": 760, "heightCssPx": 540, "decision": None, "decisionStatus": "timeout",
                            "decisionMs": 60000, "positionStatus": "not-presented", "positionMode": None,
                            "clickPoint": None, "positionMs": None,
                        })
                    elif idx == 2:
                        # Unknown decision
                        responses.append({
                            "trial": idx + 1, "key": item["id"], "task": "sharing", "condition": item["condition"],
                            "crowding": item["crowding"], "presentedAt": presented, "durationMs": 3500,
                            "widthCssPx": 760, "heightCssPx": 540, "decision": "unknown", "decisionStatus": "answered",
                            "decisionMs": 3500, "positionStatus": "not-applicable", "positionMode": None,
                            "clickPoint": None, "positionMs": 0,
                        })
                    else:
                        if truth == "shared":
                            pt = ev["points"][0]
                            pos_mode, click_pt = "point", [pt[0] + 3.0, pt[1] + 4.0]
                        elif not ev["hasScreenOverlap"]:
                            pos_mode, click_pt = "none", None
                        else:
                            rp = ev["regions"][0].representative_point()
                            pos_mode, click_pt = "point", [rp.x, rp.y]
                        responses.append({
                            "trial": idx + 1, "key": item["id"], "task": "sharing", "condition": item["condition"],
                            "crowding": item["crowding"], "presentedAt": presented, "durationMs": 6100,
                            "widthCssPx": 760, "heightCssPx": 540, "decision": truth, "decisionStatus": "answered",
                            "decisionMs": 3800, "positionStatus": "answered", "positionMode": pos_mode,
                            "clickPoint": click_pt, "positionMs": 2300,
                        })
                else:
                    truth_idx = study_analysis.tracing_truth(item, members)
                    if idx == 16:
                        # Include a false-alarm decoy click
                        decoy = next(i for i in range(4) if i not in truth_idx)
                        responses.append({
                            "trial": idx + 1, "key": item["id"], "task": "tracing", "condition": item["condition"],
                            "crowding": item["crowding"], "presentedAt": presented, "durationMs": 9500,
                            "widthCssPx": 760, "heightCssPx": 540, "status": "answered",
                            "choices": sorted(truth_idx + [decoy]), "elapsedMs": 9500,
                        })
                    else:
                        responses.append({
                            "trial": idx + 1, "key": item["id"], "task": "tracing", "condition": item["condition"],
                            "crowding": item["crowding"], "presentedAt": presented, "durationMs": 8100,
                            "widthCssPx": 760, "heightCssPx": 540, "status": "answered",
                            "choices": truth_idx, "elapsedMs": 8100,
                        })
            synthetic_logs.append({
                "schema": 3,
                "dataset": "dblp_tvcg",
                "datasetSha256": self.inputs["dataset_sha256"],
                "itemsSha256": self.inputs["items_sha256"],
                "participantId": f"p0{g + 1}",
                "group": g,
                "stage": "complete",
                "responses": responses,
                "observations": responses,
            })

        report = study_analysis.analyze_logs(synthetic_logs, self.inputs)
        self.assertEqual(report["sessions"], 4)
        self.assertEqual(report["completeSessions"], 4)
        self.assertEqual(report["groups"], {"0": 1, "1": 1, "2": 1, "3": 1})
        total_sh_timeouts = sum(v["decisionTimeouts"] for v in report["byCondition"]["sharing"].values())
        total_sh_unknown = sum(v["unknown"] for v in report["byCondition"]["sharing"].values())
        self.assertEqual(total_sh_timeouts, 4)
        self.assertEqual(total_sh_unknown, 4)
        total_tr_fa = sum(v["falseAlarmTrials"] for v in report["byCondition"]["tracing"].values())
        self.assertEqual(total_tr_fa, 4)

        # CLI output test
        with tempfile.TemporaryDirectory() as tmp:
            tmp_dir = Path(tmp)
            log_dir = tmp_dir / "logs"
            log_dir.mkdir()
            for log in synthetic_logs:
                (log_dir / f"{log['participantId']}.json").write_text(json.dumps(log), encoding="utf-8")
            out_dir = tmp_dir / "out"
            subprocess.run(
                [sys.executable, "-B", str(STUDY_DIR / "analyze_study.py"), str(log_dir), "--output", str(out_dir)],
                cwd=ROOT,
                check=True,
            )
            self.assertTrue((out_dir / "analysis_summary.json").is_file())
            self.assertTrue((out_dir / "conditions_summary.csv").is_file())
            self.assertTrue((out_dir / "participants_summary.csv").is_file())
            self.assertTrue((out_dir / "trials_scored.csv").is_file())

        # Tampered hash must be rejected
        bad = dict(synthetic_logs[0], itemsSha256="0" * 64)
        with self.assertRaises(ValueError):
            study_analysis.analyze_logs([bad], self.inputs)


if __name__ == "__main__":
    unittest.main()
