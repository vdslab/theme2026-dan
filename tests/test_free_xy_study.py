"""Unit tests for the 4-condition Free-XY Co-Opt reading study (determinism, no-leakage, distance-hack resistance, 4x4 Williams Latin square, paired stats, NASA-TLX)."""

from __future__ import annotations

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from statistics import mean, median, stdev
import subprocess
import sys
import tempfile
import unittest

from scipy import stats as scipy_stats
from shapely.geometry import LineString, Point, Polygon

ROOT = Path(__file__).resolve().parents[1]
STUDY_DIR = ROOT / "experiments" / "free_xy_coopt_01" / "study"
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
if str(STUDY_DIR) not in sys.path:
    sys.path.insert(0, str(STUDY_DIR))

from experiments.free_xy_coopt_01.study import analyze_study as study_analysis
from experiments.free_xy_coopt_01.study import generate_items as study_gen
from solve_layers_tree import layout_metrics, prepare_problem


FORBIDDEN_ITEM_KEYS = {
    "truth", "answer", "correct", "correctIndices", "sharedVertex", "shared_vertex",
    "members", "decoys", "distractors", "degree", "span", "isShared", "overlapFraction",
    "label", "name", "title",
}


def walk_keys(obj):
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield k
            yield from walk_keys(v)
    elif isinstance(obj, list):
        for elem in obj:
            yield from walk_keys(elem)


class TestFreeXyStudy(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.inputs = study_analysis.load_study_inputs()
        cls.items = cls.inputs["items"]
        cls.raw_dataset = json.loads((STUDY_DIR / "data" / "dblp_tvcg_conditions.json").read_text(encoding="utf-8"))
        cls.manifest = json.loads((STUDY_DIR / "generation_manifest.json").read_text(encoding="utf-8"))

    def test_no_leakage_and_manifest_hashes(self):
        all_keys = set(walk_keys(self.items))
        leaked = all_keys & FORBIDDEN_ITEM_KEYS
        self.assertEqual(leaked, set(), f"Forbidden leak keys found in items.json: {leaked}")

        dataset_keys = set(walk_keys(self.raw_dataset))
        self.assertEqual(dataset_keys & {"label", "name", "title"}, set())
        self.assertEqual(self.raw_dataset["schema"], 4)
        self.assertEqual(tuple(self.raw_dataset["conditions"]), study_analysis.CONDITIONS)

        # Verify numeric-only vertices/edges and identical memberships across all 4 conditions
        ref_members = {int(eid): set(vs) for eid, vs in self.raw_dataset["members"]}
        for cond in study_analysis.CONDITIONS:
            block = self.raw_dataset["layouts"][cond]
            for v in block["vertices"]:
                self.assertEqual(len(v), 3)
                self.assertIsInstance(v[0], int)
            for e in block["edges"]:
                self.assertEqual(len(e), 3)
                self.assertIsInstance(e[0], int)
                self.assertIsInstance(e[1], int)
                self.assertIsInstance(e[2], list)
                if cond == "planar_2d":
                    self.assertEqual(e[1], 0)
                self.assertEqual(set(e[2]), ref_members[e[0]])

        # Verify manifest SHA-256 matches actual files
        self.assertEqual(self.manifest["studyDatasetSha256"], self.inputs["dataset_sha256"])
        self.assertEqual(self.manifest["itemsSha256"], self.inputs["items_sha256"])
        for cond, meta in self.manifest["sourceLayouts"].items():
            src_path = ROOT / meta["path"]
            self.assertTrue(src_path.is_file(), f"Missing source layout: {src_path}")
            self.assertEqual(sha256(src_path.read_bytes()).hexdigest(), meta["sha256"])

    def test_generate_items_determinism(self):
        with tempfile.TemporaryDirectory() as tmp:
            out_a = Path(tmp) / "run_a"
            out_b = Path(tmp) / "run_b"
            for out_dir in (out_a, out_b):
                subprocess.run(
                    [sys.executable, "-B", str(STUDY_DIR / "generate_items.py"), "--output-dir", str(out_dir)],
                    cwd=ROOT,
                    check=True,
                    capture_output=True,
                    text=True,
                )
            for rel in ("items.json", "data/dblp_tvcg_conditions.json"):
                bytes_a = (out_a / rel).read_bytes()
                bytes_b = (out_b / rel).read_bytes()
                self.assertEqual(bytes_a, bytes_b, f"Non-deterministic output in {rel}")
                self.assertEqual(bytes_a, (STUDY_DIR / rel).read_bytes(), f"Committed {rel} differs from fresh generation")

    def test_zero_overlap_violations_and_item_geometry(self):
        members = self.inputs["members"]
        for cond in study_analysis.CONDITIONS:
            block = self.raw_dataset["layouts"][cond]
            if cond != "planar_2d":
                problem = prepare_problem(
                    {
                        "nodes": [{"id": v[0], "x": v[1], "y": v[2]} for v in block["vertices"]],
                        "hyperedges": [{"id": e[0], "nodes": e[2]} for e in block["edges"]],
                    },
                    reg=1e-5,
                )
                layers = [e[1] for e in block["edges"]]
                self.assertEqual(layout_metrics(problem, layers)["overlap_violation_count"], 0)

        # Sharing items across all 4 conditions
        sharing_main = self.items["sharing"]
        self.assertEqual(len(sharing_main), 16)
        truth_counts = Counter()
        seen_pairs = set()
        for row in sharing_main + self.items["practice"]["sharing"]:
            a, b = row["pair"]
            self.assertNotEqual(a, b)
            self.assertNotIn(frozenset((a, b)), seen_pairs)
            seen_pairs.add(frozenset((a, b)))
            common = members[a] & members[b]
            self.assertIn(len(common), (0, 1))
            for cond in study_analysis.CONDITIONS:
                ctx = row["contextByCondition"][cond]
                self.assertEqual(len(ctx), 8)
                self.assertTrue(set(ctx).isdisjoint({a, b}))
                layout = self.inputs["layouts"][cond]
                if cond != "planar_2d":
                    self.assertNotEqual(layout["layers"][a], layout["layers"][b])
                poly_a = Polygon([layout["points"][u] for u in layout["rings"][a]])
                poly_b = Polygon([layout["points"][u] for u in layout["rings"][b]])
                frac = poly_a.intersection(poly_b).area / min(poly_a.area, poly_b.area)
                self.assertGreaterEqual(frac, study_gen.MIN_SHARING_OVERLAP_FRAC)
            if row in sharing_main:
                truth_counts[bool(common)] += 1
        self.assertEqual(truth_counts, {True: 8, False: 8})

        # Tracing items across all 4 conditions + disjointness from sharing pairs
        tracing_main = self.items["tracing"]
        self.assertEqual(len(tracing_main), 8)
        sharing_edges = {e for r in sharing_main + self.items["practice"]["sharing"] for e in r["pair"]}
        deg_counts = Counter()
        for row in tracing_main + self.items["practice"]["tracing"]:
            v = row["vertex"]
            incident = {eid for eid, vs in members.items() if v in vs}
            self.assertIn(len(incident), (2, 3))
            for cond in study_analysis.CONDITIONS:
                cands = row["candidatesByCondition"][cond]
                ctx = row["contextByCondition"][cond]
                self.assertEqual(len(cands), 4)
                self.assertEqual(len(set(cands)), 4)
                self.assertTrue(set(cands).isdisjoint(sharing_edges))
                self.assertTrue(set(ctx).isdisjoint(set(cands)))
                self.assertTrue(incident.issubset(set(cands)))
                if cond != "planar_2d":
                    layers_map = self.inputs["layouts"][cond]["layers"]
                    self.assertGreaterEqual(len({layers_map[e] for e in incident}), 2)
            if row in tracing_main:
                deg_counts[len(incident)] += 1
        self.assertEqual(deg_counts, {2: 4, 3: 4})

    def test_tracing_distance_hack_resistance_all_25d_conditions(self):
        members = self.inputs["members"]
        nearest1_correct = 0
        thresh8_correct = 0
        thresh5_correct = 0
        intersect_correct = 0
        total_evals = 0

        for item in self.items["tracing"]:
            v = item["vertex"]
            for cond in ("sequential_2d_z", "fixed_xy_25d", "joint_free_xy_25d"):
                total_evals += 1
                cands = item["candidatesByCondition"][cond]
                truth_set = {eid for eid in cands if v in members[eid]}
                layout = self.inputs["layouts"][cond]
                points = layout["points"]
                layers = layout["layers"]
                rings = layout["rings"]

                to_svg = study_analysis._make_25d_projector(layout, members, cands)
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

                decoy_min_dist = min(d for eid, d in vertex_dists.items() if eid not in truth_set)
                self.assertLessEqual(decoy_min_dist, 7.5, f"{item['id']} {cond} decoy too far: {decoy_min_dist}")

                if {min(cands, key=lambda eid: vertex_dists[eid])} == truth_set:
                    nearest1_correct += 1
                if {eid for eid in cands if vertex_dists[eid] <= 8.0} == truth_set:
                    thresh8_correct += 1
                if {eid for eid in cands if vertex_dists[eid] <= 5.0} == truth_set:
                    thresh5_correct += 1
                if {eid for eid in cands if poly_dists[eid] <= 1.0} == truth_set:
                    intersect_correct += 1

        self.assertEqual(nearest1_correct, 0)
        self.assertEqual(thresh8_correct, 0)
        self.assertLess(thresh5_correct, total_evals)
        self.assertLess(intersect_correct, total_evals)

    def test_latin_square_counterbalancing_and_js_parity(self):
        members = self.inputs["members"]
        schedules = [study_analysis.assign_trials(self.items, members, g) for g in range(4)]

        for g, sched in enumerate(schedules):
            self.assertEqual(len(sched), 24)
            self.assertEqual(len({row["id"] for row in sched}), 24)
            sh = sched[:16]
            tr = sched[16:]
            self.assertEqual(Counter(r["condition"] for r in sh), {c: 4 for c in study_analysis.SHARING_CONDITIONS})
            self.assertEqual(Counter(r["condition"] for r in tr), {c: 2 for c in study_analysis.TRACING_CONDITIONS})
            for cond in study_analysis.SHARING_CONDITIONS:
                truths = Counter(study_analysis.membership_truth(r["pair"], members) for r in sh if r["condition"] == cond)
                self.assertEqual(truths, {"shared": 2, "disjoint": 2}, f"Group {g} {cond} unbalanced")
            for cond in study_analysis.TRACING_CONDITIONS:
                degs = Counter(len(study_analysis.tracing_truth(r, members, cond)) for r in tr if r["condition"] == cond)
                self.assertEqual(degs, {2: 1, 3: 1}, f"Group {g} {cond} tracing unbalanced")

        # Across-group checks: every sharing & tracing item seen in all 4 conditions, every position balanced
        for item in self.items["sharing"]:
            conds = [next(r["condition"] for r in sched if r["id"] == item["id"]) for sched in schedules]
            self.assertEqual(set(conds), set(study_analysis.SHARING_CONDITIONS))
        for item in self.items["tracing"]:
            conds = [next(r["condition"] for r in sched if r["id"] == item["id"]) for sched in schedules]
            self.assertEqual(set(conds), set(study_analysis.TRACING_CONDITIONS))
        for pos in range(24):
            conds = [sched[pos]["condition"] for sched in schedules]
            self.assertEqual(set(conds), set(study_analysis.CONDITIONS), f"Position {pos} unbalanced")

        # Parity check with study_protocol.js via Node
        js_script = """
import { readFileSync } from 'node:fs';
import { assignTrials, computeNasaTlxScore, groupFromParticipantId, prepareStudyDataset } from './experiments/free_xy_coopt_01/study/study_protocol.js';
const items = JSON.parse(readFileSync('experiments/free_xy_coopt_01/study/items.json', 'utf8'));
const raw = JSON.parse(readFileSync('experiments/free_xy_coopt_01/study/data/dblp_tvcg_conditions.json', 'utf8'));
const data = prepareStudyDataset(raw);
const out = {
  groups: [0, 1, 2, 3].map(g => assignTrials(items, data.incidence, g).map(r => [r.id, r.task, r.condition, r.candidates ?? null, r.context])),
  ids: ['p01', 'p02', 'p03', 'p04'].map(groupFromParticipantId),
  tlx: computeNasaTlxScore({ mental: 40, physical: 20, temporal: 30, performance: 35, effort: 45, frustration: 10 }),
};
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
        self.assertEqual(js_out["tlx"], 30.0)
        for g in range(4):
            py_seq = [
                [r["id"], r["task"], r["condition"], r.get("candidates"), r["context"]]
                for r in schedules[g]
            ]
            self.assertEqual(js_out["groups"][g], py_seq)

    def test_analyze_study_stats_effect_sizes_and_tlx(self):
        members = self.inputs["members"]
        synthetic_logs = []
        # Create 8 participants (2 per Latin square group) with known condition differences
        for p_idx in range(8):
            g = p_idx % 4
            sched = study_analysis.assign_trials(self.items, members, g)
            responses = []
            t0 = 1_765_000_000_000 + p_idx * 1_000_000
            for idx, item in enumerate(sched):
                cond = item["condition"]
                presented = t0 + idx * 15_000
                if item["task"] == "sharing":
                    ev = study_analysis.sharing_evidence_geometry(self.inputs, item, cond)
                    truth = ev["truth"]
                    # Make planar_2d miss 2 per participant and sequential_2d_z miss 1 per participant, joint_free_xy_25d 100%
                    if cond == "planar_2d" and (idx % 4 in (0, 1)):
                        decision = "disjoint" if truth == "shared" else "shared"
                        dec_ms = 9000 + p_idx * 100
                    elif cond == "sequential_2d_z" and (idx % 4 == 0):
                        decision = "disjoint" if truth == "shared" else "shared"
                        dec_ms = 7500 + p_idx * 100
                    elif cond == "fixed_xy_25d" and p_idx % 2 == 0 and (idx % 4 == 0):
                        decision = "disjoint" if truth == "shared" else "shared"
                        dec_ms = 6500 + p_idx * 100
                    else:
                        decision = truth
                        dec_ms = 4000 + p_idx * 50

                    if truth == "shared":
                        pt = ev["points"][0]
                        pos_mode, click_pt = "point", [pt[0] + 3.0, pt[1] + 4.0]
                    elif not ev["hasScreenOverlap"]:
                        pos_mode, click_pt = "none", None
                    else:
                        rp = ev["regions"][0].representative_point()
                        pos_mode, click_pt = "point", [rp.x, rp.y]
                    responses.append({
                        "trial": idx + 1, "key": item["id"], "task": "sharing", "condition": cond,
                        "crowding": item["crowding"], "presentedAt": presented, "durationMs": dec_ms + 2000,
                        "widthCssPx": 760, "heightCssPx": 540, "decision": decision, "decisionStatus": "answered",
                        "decisionMs": dec_ms, "positionStatus": "answered", "positionMode": pos_mode,
                        "clickPoint": click_pt, "positionMs": 2000,
                    })
                else:
                    truth_idx = study_analysis.tracing_truth(item, members, cond)
                    # Make planar_2d miss 1 tracing trial and sequential_2d_z false-alarm on even participants
                    if cond == "planar_2d" and idx < 20:
                        decoy = next(i for i in range(4) if i not in truth_idx)
                        choices = sorted(truth_idx + [decoy])
                        el_ms = 14000 + p_idx * 150
                    elif cond == "sequential_2d_z" and p_idx % 2 == 0 and idx < 20:
                        decoy = next(i for i in range(4) if i not in truth_idx)
                        choices = sorted(truth_idx + [decoy])
                        el_ms = 11000 + p_idx * 120
                    else:
                        choices = truth_idx
                        el_ms = 7000 + p_idx * 80
                    responses.append({
                        "trial": idx + 1, "key": item["id"], "task": "tracing", "condition": cond,
                        "crowding": item["crowding"], "presentedAt": presented, "durationMs": el_ms,
                        "widthCssPx": 760, "heightCssPx": 540, "status": "answered",
                        "choices": choices, "elapsedMs": el_ms,
                    })

            tlx = {
                "mental": 40 + p_idx * 2,
                "physical": 15 + p_idx,
                "temporal": 30 + p_idx * 2,
                "performance": 25 + p_idx,
                "effort": 45 + p_idx * 2,
                "frustration": 20 + p_idx,
                "byPresentation": {"planar_2d": 70 + p_idx, "oblique_25d": 35 + p_idx},
                "comment": f"participant {p_idx + 1}",
            }
            synthetic_logs.append({
                "schema": 4,
                "dataset": "dblp_tvcg",
                "datasetSha256": self.inputs["dataset_sha256"],
                "itemsSha256": self.inputs["items_sha256"],
                "participantId": f"p{p_idx + 1:02d}",
                "group": g,
                "stage": "complete",
                "responses": responses,
                "observations": responses,
                "nasaTlx": tlx,
            })

        report = study_analysis.analyze_logs(synthetic_logs, self.inputs)
        self.assertEqual(report["sessions"], 8)
        self.assertEqual(report["completeSessions"], 8)
        self.assertEqual(report["groups"], {"0": 2, "1": 2, "2": 2, "3": 2})

        # Verify paired stats hand-calculation for joint_free_xy_25d vs planar_2d sharing_accuracy
        comp = report["pairedComparisons"]["joint_free_xy_25d_vs_planar_2d"]["metrics"]["sharing_accuracy"]
        vals_a = [p["sharingByCondition"]["joint_free_xy_25d"]["accuracy"] for p in report["byParticipant"]]
        vals_b = [p["sharingByCondition"]["planar_2d"]["accuracy"] for p in report["byParticipant"]]
        deltas = [a - b for a, b in zip(vals_a, vals_b)]
        self.assertEqual(comp["n"], 8)
        self.assertAlmostEqual(comp["meanDelta"], mean(deltas), places=9)
        self.assertAlmostEqual(comp["medianDelta"], median(deltas), places=9)

        # Verify paired stats with non-zero variance on sharing_decision_median_ms
        comp_rt = report["pairedComparisons"]["joint_free_xy_25d_vs_planar_2d"]["metrics"]["sharing_decision_median_ms"]
        rt_a = [p["sharingByCondition"]["joint_free_xy_25d"]["decisionMedianMs"] for p in report["byParticipant"]]
        rt_b = [p["sharingByCondition"]["planar_2d"]["decisionMedianMs"] for p in report["byParticipant"]]
        rt_deltas = [a - b for a, b in zip(rt_a, rt_b)]
        expected_t = scipy_stats.ttest_rel(rt_a, rt_b)
        expected_w = scipy_stats.wilcoxon(rt_a, rt_b, zero_method="wilcox")
        self.assertAlmostEqual(comp_rt["meanDelta"], mean(rt_deltas), places=6)
        self.assertAlmostEqual(comp_rt["cohensDz"], mean(rt_deltas) / stdev(rt_deltas), places=6)
        self.assertAlmostEqual(comp_rt["pairedTStat"], float(expected_t.statistic), places=6)
        self.assertAlmostEqual(comp_rt["pairedPValue"], float(expected_t.pvalue), places=9)
        self.assertAlmostEqual(comp_rt["wilcoxonStat"], float(expected_w.statistic), places=6)
        self.assertAlmostEqual(comp_rt["wilcoxonPValue"], float(expected_w.pvalue), places=9)

        # Verify NASA-TLX summary
        tlx_sum = report["nasaTlxSummary"]
        self.assertEqual(tlx_sum["n"], 8)
        expected_overalls = [
            mean([40 + i * 2, 15 + i, 30 + i * 2, 25 + i, 45 + i * 2, 20 + i])
            for i in range(8)
        ]
        self.assertAlmostEqual(tlx_sum["dimensions"]["overall"]["mean"], mean(expected_overalls), places=6)
        self.assertAlmostEqual(tlx_sum["dimensions"]["overall"]["sd"], stdev(expected_overalls), places=6)
        self.assertAlmostEqual(tlx_sum["oblique25dMinusPlanar2dLoad"]["meanDelta"], -35.0, places=6)

        # CLI CSV/JSON outputs check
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
                capture_output=True,
                text=True,
            )
            for fname in (
                "analysis_summary.json",
                "conditions_summary.csv",
                "participants_summary.csv",
                "trials_scored.csv",
                "paired_comparisons.csv",
                "nasa_tlx_summary.csv",
            ):
                self.assertTrue((out_dir / fname).is_file(), f"Missing analysis output: {fname}")

        # Reject tampered hash and out-of-range NASA-TLX
        bad_hash = dict(synthetic_logs[0], itemsSha256="0" * 64)
        with self.assertRaises(ValueError):
            study_analysis.analyze_logs([bad_hash], self.inputs)

        bad_tlx = dict(synthetic_logs[0], nasaTlx={**synthetic_logs[0]["nasaTlx"], "mental": 120})
        with self.assertRaises(ValueError):
            study_analysis.analyze_logs([bad_tlx], self.inputs)

    def test_check_browser_auto_creates_output_dirs(self):
        script_path = STUDY_DIR / "check_browser.mjs"
        src = script_path.read_text(encoding="utf-8")
        self.assertIn("mkdir", src)
        self.assertIn("recursive: true", src)

        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            log_dir = tmp_path / "nested_logs" / "auto_out"
            shot_dir = tmp_path / "nested_shots" / "auto_png"
            self.assertFalse(log_dir.exists())
            self.assertFalse(shot_dir.exists())

            js_code = """
import { ensureOutputDirs } from './experiments/free_xy_coopt_01/study/check_browser.mjs';
const res = await ensureOutputDirs(process.env.TEST_LOG_DIR, process.env.TEST_SHOT_DIR);
console.log(JSON.stringify(res));
"""
            proc = subprocess.run(
                ["node", "--input-type=module", "-e", js_code],
                cwd=ROOT,
                env={
                    **subprocess.os.environ,
                    "TEST_LOG_DIR": str(log_dir),
                    "TEST_SHOT_DIR": str(shot_dir),
                },
                capture_output=True,
                text=True,
                check=True,
                timeout=20,
            )
            parsed = json.loads(proc.stdout.strip())
            self.assertEqual(Path(parsed["outDir"]).resolve(), log_dir.resolve())
            self.assertEqual(Path(parsed["shotDir"]).resolve(), shot_dir.resolve())
            self.assertIsNone(parsed["tempFallback"])
            self.assertTrue(log_dir.is_dir(), "check_browser.mjs must auto-create logDir")
            self.assertTrue(shot_dir.is_dir(), "check_browser.mjs must auto-create shotDir")


if __name__ == "__main__":
    unittest.main()
