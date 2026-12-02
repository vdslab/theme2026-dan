#!/usr/bin/env python3
"""Verify participant logs against source geometry and compute condition/participant metrics."""

from __future__ import annotations

import argparse
import csv
from hashlib import sha256
import json
from math import ceil, cos, hypot, radians, sin, sqrt
from pathlib import Path
from statistics import mean, median
import sys

from shapely.geometry import Point, Polygon


STUDY_DIR = Path(__file__).resolve().parent
DEFAULT_ITEMS = STUDY_DIR / "items.json"
DEFAULT_DATASET = STUDY_DIR / "data" / "dblp_tvcg.json"

LIMIT_MS = 60_000
POSITION_TOLERANCE_PX = 14.0
SVG_WIDTH = 760
SVG_HEIGHT = 540
ELEVATION_DEG = 35
Z_BASE = -1.5
SHARING_CONDITIONS = ("planar_2d", "layered_2d", "first_fit_25d", "proposed_25d")
TRACING_CONDITIONS = ("first_fit_25d", "proposed_25d")
WILLIAMS_4X4 = (
    (0, 1, 3, 2),
    (1, 2, 0, 3),
    (2, 3, 1, 0),
    (3, 0, 2, 1),
)


def sha256_bytes(data: bytes) -> str:
    return sha256(data).hexdigest()


def load_study_inputs(items_path: Path = DEFAULT_ITEMS, dataset_path: Path = DEFAULT_DATASET) -> dict:
    items_raw = items_path.read_bytes()
    dataset_raw = dataset_path.read_bytes()
    items = json.loads(items_raw.decode("utf-8"))
    dataset = json.loads(dataset_raw.decode("utf-8"))
    items_sha = sha256_bytes(items_raw)
    dataset_sha = sha256_bytes(dataset_raw)
    if dataset_sha != items["datasetSha256"]:
        raise ValueError("Dataset SHA-256 does not match items.json.")

    points = {int(vid): (float(x), float(y)) for vid, x, y in dataset["vertices"]}
    prop_layers = {int(eid): int(pz) for eid, pz, _, _ in dataset["edges"]}
    ff_layers = {int(eid): int(fz) for eid, _, fz, _ in dataset["edges"]}
    rings = {int(eid): [int(v) for v in nodes] for eid, _, _, nodes in dataset["edges"]}
    members = {int(eid): set(nodes) for eid, _, _, nodes in dataset["edges"]}

    xs = [x for x, _ in points.values()]
    ys = [y for _, y in points.values()]
    extent = max(max(xs) - min(xs), max(ys) - min(ys), 1e-6)
    step = extent / 100.0
    return {
        "items": items,
        "items_sha256": items_sha,
        "dataset_sha256": dataset_sha,
        "points": points,
        "prop_layers": prop_layers,
        "ff_layers": ff_layers,
        "rings": rings,
        "members": members,
        "step": step,
    }


def membership_truth(pair: list[int], members: dict[int, set[int]]) -> str:
    a, b = pair
    return "shared" if (members[a] & members[b]) else "disjoint"


def tracing_truth(item: dict, members: dict[int, set[int]]) -> list[int]:
    v = item["vertex"]
    return [idx for idx, eid in enumerate(item["candidates"]) if v in members[eid]]


def assign_trials(items: dict, members: dict[int, set[int]], group: int) -> list[dict]:
    if group not in (0, 1, 2, 3):
        raise ValueError(f"Group must be 0..3, got {group!r}")

    shared_rows = sorted(
        (r for r in items["sharing"] if membership_truth(r["pair"], members) == "shared"),
        key=lambda r: (r["crowding"], r["pair"][0], r["pair"][1]),
    )
    disjoint_rows = sorted(
        (r for r in items["sharing"] if membership_truth(r["pair"], members) == "disjoint"),
        key=lambda r: (r["crowding"], r["pair"][0], r["pair"][1]),
    )
    if len(shared_rows) != 8 or len(disjoint_rows) != 8:
        raise ValueError("Expected 8 shared and 8 disjoint sharing items.")

    def map_quartet(quartet):
        out = {}
        for j, row in enumerate(quartet):
            c_idx = (j + group) % 4
            out[c_idx] = {**row, "task": "sharing", "condition": SHARING_CONDITIONS[c_idx]}
        return out

    m_sq0 = map_quartet([shared_rows[i] for i in (0, 2, 4, 6)])
    m_sq1 = map_quartet([shared_rows[i] for i in (1, 3, 5, 7)])
    m_dq0 = map_quartet([disjoint_rows[i] for i in (0, 2, 4, 6)])
    m_dq1 = map_quartet([disjoint_rows[i] for i in (1, 3, 5, 7)])

    w0 = WILLIAMS_4X4[group]
    w1 = WILLIAMS_4X4[(group + 2) % 4]
    sharing_trials = [
        m_sq0[w0[0]], m_dq0[w0[1]], m_sq0[w0[2]], m_dq0[w0[3]],
        m_dq0[w0[0]], m_sq0[w0[1]], m_dq0[w0[2]], m_sq0[w0[3]],
        m_dq1[w1[0]], m_sq1[w1[1]], m_dq1[w1[2]], m_sq1[w1[3]],
        m_sq1[w1[0]], m_dq1[w1[1]], m_sq1[w1[2]], m_dq1[w1[3]],
    ]

    deg2 = sorted(
        (r for r in items["tracing"] if len(tracing_truth(r, members)) == 2),
        key=lambda r: (r["crowding"], r["vertex"]),
    )
    deg3 = sorted(
        (r for r in items["tracing"] if len(tracing_truth(r, members)) == 3),
        key=lambda r: (r["crowding"], r["vertex"]),
    )
    if len(deg2) != 4 or len(deg3) != 4:
        raise ValueError("Expected 4 deg-2 and 4 deg-3 tracing items.")

    flip = group % 2

    def assign_pair(pair, offset):
        c0 = (flip + offset) % 2
        c1 = 1 - c0
        return (
            {**pair[0], "task": "tracing", "condition": TRACING_CONDITIONS[c0]},
            {**pair[1], "task": "tracing", "condition": TRACING_CONDITIONS[c1]},
        )

    t2a, t2b = assign_pair((deg2[0], deg2[1]), 0)
    t2c, t2d = assign_pair((deg2[2], deg2[3]), 1)
    t3a, t3b = assign_pair((deg3[0], deg3[1]), 1)
    t3c, t3d = assign_pair((deg3[2], deg3[3]), 0)
    tracing_trials = [t2a, t3a, t2b, t3b, t3c, t2c, t3d, t2d]
    if group >= 2:
        tracing_trials.reverse()

    return sharing_trials + tracing_trials


def _target_bbox(inputs: dict, face_ids: list[int]) -> dict:
    points = inputs["points"]
    members = inputs["members"]
    ff = inputs["ff_layers"]
    prop = inputs["prop_layers"]
    step = inputs["step"]
    xs = [points[u][0] for fid in face_ids for u in members[fid]]
    ys = [points[u][1] for fid in face_ids for u in members[fid]]
    dx = max(max(xs) - min(xs), step * 2.0)
    dy = max(max(ys) - min(ys), step * 2.0)
    pad = max(dx, dy) * 0.12
    gx0, gx1 = min(xs) - pad, max(xs) + pad
    gy0, gy1 = min(ys) - pad, max(ys) + pad
    max_z = max(max(ff[fid], prop[fid]) for fid in face_ids)
    return {"gx0": gx0, "gx1": gx1, "gy0": gy0, "gy1": gy1, "cxW": (gx0 + gx1) / 2.0, "cyW": (gy0 + gy1) / 2.0, "maxZ": max_z}


def _project_world(dx: float, dy: float, z: float, step: float) -> tuple[float, float]:
    angle = radians(ELEVATION_DEG)
    u = (dy - dx) * (0.5 ** 0.5)
    v = sin(angle) * (dx + dy) * (0.5 ** 0.5) - cos(angle) * z * step
    return (u, v)


def _make_25d_projector(inputs: dict, face_ids: list[int]):
    box = _target_bbox(inputs, face_ids)
    step = inputs["step"]
    proj_corners = [
        _project_world(x - box["cxW"], y - box["cyW"], z, step)
        for x in (box["gx0"], box["gx1"])
        for y in (box["gy0"], box["gy1"])
        for z in (Z_BASE, box["maxZ"])
    ]
    pxs = [p[0] for p in proj_corners]
    pys = [p[1] for p in proj_corners]
    scale = min(
        (SVG_WIDTH - 110.0) / max(max(pxs) - min(pxs), step),
        (SVG_HEIGHT - 90.0) / max(max(pys) - min(pys), step),
    )
    pcx, pcy = (min(pxs) + max(pxs)) / 2.0, (min(pys) + max(pys)) / 2.0

    def to_svg(x: float, y: float, z: float) -> tuple[float, float]:
        u, v = _project_world(x - box["cxW"], y - box["cyW"], z, step)
        return (SVG_WIDTH / 2.0 + (u - pcx) * scale, SVG_HEIGHT / 2.0 + (v - pcy) * scale)

    return to_svg


def _make_2d_panel_projector(box: dict, rect: tuple[float, float, float, float]):
    rx, ry, rw, rh = rect
    gx0, gx1, gy0, gy1 = box["gx0"], box["gx1"], box["gy0"], box["gy1"]
    scale = min((rw - 16.0) / (gx1 - gx0), (rh - 16.0) / (gy1 - gy0))
    cx = rx + rw / 2.0
    cy = ry + rh / 2.0
    mx = (gx0 + gx1) / 2.0
    my = (gy0 + gy1) / 2.0

    def proj2d(x: float, y: float) -> tuple[float, float]:
        return (cx + (x - mx) * scale, cy - (y - my) * scale)

    return proj2d


def sharing_evidence_geometry(inputs: dict, item: dict, condition: str) -> dict:
    """Compute exact projected evidence targets in SVG px for sharing position scoring."""
    points = inputs["points"]
    rings = inputs["rings"]
    members = inputs["members"]
    prop = inputs["prop_layers"]
    ff = inputs["ff_layers"]
    a, b = item["pair"]
    common = sorted(members[a] & members[b])
    truth = "shared" if common else "disjoint"
    box = _target_bbox(inputs, item["pair"])

    if condition == "planar_2d":
        proj2d = _make_2d_panel_projector(box, (48.0, 34.0, SVG_WIDTH - 96.0, SVG_HEIGHT - 58.0))
        if truth == "shared":
            pt = proj2d(*points[common[0]])
            return {"truth": truth, "hasScreenOverlap": True, "points": [pt], "regions": []}
        poly_a = Polygon([proj2d(*points[u]) for u in rings[a]])
        poly_b = Polygon([proj2d(*points[u]) for u in rings[b]])
        inter = poly_a.intersection(poly_b)
        return {"truth": truth, "hasScreenOverlap": not inter.is_empty, "points": [], "regions": [inter] if not inter.is_empty else []}

    if condition == "layered_2d":
        all_ids = [*item["context"], a, b]
        layers = sorted({prop[fid] for fid in all_ids})
        n = len(layers)
        cols = 2 if n <= 4 else 3 if n <= 6 else 4 if n <= 8 else 5
        rows = ceil(n / cols)
        ox, oy, ow, oh = 18.0, 26.0, SVG_WIDTH - 36.0, SVG_HEIGHT - 42.0
        gap = 10.0
        cw = (ow - gap * (cols - 1)) / cols
        ch = (oh - gap * (rows - 1)) / rows
        panel_proj = {}
        for idx, z in enumerate(layers):
            col, row = idx % cols, idx // cols
            rx = ox + col * (cw + gap)
            ry = oy + row * (ch + gap)
            panel_proj[z] = _make_2d_panel_projector(box, (rx + 14.0, ry + 18.0, cw - 22.0, ch - 28.0))
        if truth == "shared":
            vx, vy = points[common[0]]
            pts = [panel_proj[prop[a]](vx, vy), panel_proj[prop[b]](vx, vy)]
            return {"truth": truth, "hasScreenOverlap": False, "points": pts, "regions": []}
        # In layered_2d, A and B are in separate panels (no screen overlap); allow either "none" or clicking XY overlap in A/B panel
        poly_xy_a = Polygon([points[u] for u in rings[a]])
        poly_xy_b = Polygon([points[u] for u in rings[b]])
        inter_xy = poly_xy_a.intersection(poly_xy_b)
        regions = []
        if not inter_xy.is_empty and inter_xy.geom_type in ("Polygon", "MultiPolygon"):
            geoms = [inter_xy] if inter_xy.geom_type == "Polygon" else list(inter_xy.geoms)
            for z in (prop[a], prop[b]):
                p2 = panel_proj[z]
                for g in geoms:
                    regions.append(Polygon([p2(x, y) for x, y in g.exterior.coords]))
        return {"truth": truth, "hasScreenOverlap": False, "points": [], "regions": regions}

    # 2.5D (first_fit_25d or proposed_25d)
    layers_map = ff if condition == "first_fit_25d" else prop
    to_svg = _make_25d_projector(inputs, item["pair"])
    za, zb = layers_map[a], layers_map[b]
    if truth == "shared":
        vx, vy = points[common[0]]
        pts = [to_svg(vx, vy, za), to_svg(vx, vy, zb), to_svg(vx, vy, Z_BASE)]
        return {"truth": truth, "hasScreenOverlap": True, "points": pts, "regions": []}

    poly_a = Polygon([to_svg(*points[u], za) for u in rings[a]])
    poly_b = Polygon([to_svg(*points[u], zb) for u in rings[b]])
    upper_inter = poly_a.intersection(poly_b)
    has_upper = (not upper_inter.is_empty) and upper_inter.area > 1e-6

    base_a = Polygon([to_svg(*points[u], Z_BASE) for u in rings[a]])
    base_b = Polygon([to_svg(*points[u], Z_BASE) for u in rings[b]])
    base_inter = base_a.intersection(base_b)
    regions = [g for g in (upper_inter, base_inter) if not g.is_empty]
    return {"truth": truth, "hasScreenOverlap": has_upper, "points": [], "regions": regions}


def verify_and_score_log(log: dict, inputs: dict) -> dict:
    items = inputs["items"]
    members = inputs["members"]

    if log.get("schema") != 3:
        raise ValueError("Unsupported log schema (expected 3).")
    if log.get("itemsSha256") != inputs["items_sha256"] or log.get("datasetSha256") != inputs["dataset_sha256"]:
        raise ValueError(f"SHA-256 mismatch for participant {log.get('participantId')}.")
    participant = str(log.get("participantId", "")).strip()
    if not participant:
        raise ValueError("Missing participantId.")
    group = int(log["group"])
    trials = assign_trials(items, members, group)
    observations = log.get("observations", log.get("responses", []))
    if len(observations) > len(trials):
        raise ValueError(f"Too many observations for {participant}: {len(observations)} > {len(trials)}")

    scored_rows = []
    for idx, obs in enumerate(observations):
        item = trials[idx]
        if obs["trial"] != idx + 1 or obs["key"] != item["id"] or obs["task"] != item["task"] or obs["condition"] != item["condition"]:
            raise ValueError(f"Trial {idx + 1} schedule mismatch for {participant}.")
        if obs["widthCssPx"] <= 0 or obs["heightCssPx"] <= 0:
            raise ValueError(f"Invalid viewport dimensions at trial {idx + 1}.")
        if not (0 <= obs["durationMs"] <= LIMIT_MS):
            raise ValueError(f"Invalid durationMs at trial {idx + 1}: {obs['durationMs']}")

        if item["task"] == "sharing":
            ev = sharing_evidence_geometry(inputs, item, item["condition"])
            truth = ev["truth"]
            decision = obs.get("decision")
            decision_status = obs.get("decisionStatus")
            pos_status = obs.get("positionStatus")
            pos_mode = obs.get("positionMode")
            click_pt = obs.get("clickPoint")

            decision_correct = decision == truth
            false_positive = truth == "disjoint" and decision == "shared"
            false_negative = truth == "shared" and decision == "disjoint"

            pos_error = None
            pos_correct = None
            if decision in ("shared", "disjoint") and pos_status == "answered":
                if pos_mode == "point" and isinstance(click_pt, list) and len(click_pt) == 2:
                    pt_geom = Point(float(click_pt[0]), float(click_pt[1]))
                    if truth == "shared":
                        pos_error = min(hypot(pt_geom.x - tx, pt_geom.y - ty) for tx, ty in ev["points"])
                    elif ev["regions"]:
                        pos_error = min(pt_geom.distance(reg) for reg in ev["regions"])
                    pos_correct = pos_error is not None and pos_error <= POSITION_TOLERANCE_PX
                elif pos_mode == "none":
                    pos_correct = (truth == "disjoint") and (not ev["hasScreenOverlap"])
                elif pos_mode == "unknown":
                    pos_correct = False
            elif pos_status in ("timeout", "interrupted"):
                pos_correct = False

            scored_rows.append(
                {
                    "participantId": participant,
                    "group": group,
                    "trial": obs["trial"],
                    "key": obs["key"],
                    "task": "sharing",
                    "condition": obs["condition"],
                    "crowding": item["crowding"],
                    "truth": truth,
                    "decision": decision,
                    "decisionStatus": decision_status,
                    "decisionCorrect": decision_correct,
                    "falsePositive": false_positive,
                    "falseNegative": false_negative,
                    "decisionMs": obs.get("decisionMs"),
                    "positionStatus": pos_status,
                    "positionMode": pos_mode,
                    "clickPoint": click_pt,
                    "positionErrorPx": pos_error,
                    "positionCorrect": pos_correct,
                    "positionMs": obs.get("positionMs"),
                    "durationMs": obs["durationMs"],
                }
            )
        else:
            truth_indices = sorted(tracing_truth(item, members))
            choices = sorted({int(c) for c in obs.get("choices", [])})
            status = obs.get("status")
            correct = status == "answered" and choices == truth_indices
            false_alarms = len(set(choices) - set(truth_indices))
            misses = len(set(truth_indices) - set(choices))
            scored_rows.append(
                {
                    "participantId": participant,
                    "group": group,
                    "trial": obs["trial"],
                    "key": obs["key"],
                    "task": "tracing",
                    "condition": obs["condition"],
                    "crowding": item["crowding"],
                    "truthIndices": truth_indices,
                    "choices": choices,
                    "status": status,
                    "correct": correct,
                    "falseAlarmCount": false_alarms,
                    "hasFalseAlarm": false_alarms > 0,
                    "missCount": misses,
                    "elapsedMs": obs.get("elapsedMs", obs["durationMs"]),
                    "durationMs": obs["durationMs"],
                }
            )

    return {
        "participantId": participant,
        "group": group,
        "complete": len(log.get("responses", [])) == len(trials) and log.get("stage") == "complete",
        "observedTrials": len(scored_rows),
        "plannedTrials": len(trials),
        "rows": scored_rows,
    }


def _safe_median(values: list[float]) -> float | None:
    return float(median(values)) if values else None


def _safe_mean(values: list[float]) -> float | None:
    return float(mean(values)) if values else None


def summarize_sharing(rows: list[dict]) -> dict:
    n = len(rows)
    negatives = [r for r in rows if r["truth"] == "disjoint"]
    positives = [r for r in rows if r["truth"] == "shared"]
    correct = [r for r in rows if r["decisionCorrect"]]
    fps = [r for r in negatives if r["falsePositive"]]
    fns = [r for r in positives if r["falseNegative"]]
    dec_times = [r["decisionMs"] for r in rows if r["decisionMs"] is not None]
    cor_dec_times = [r["decisionMs"] for r in correct if r["decisionMs"] is not None]

    pos_eval = [r for r in rows if r["positionCorrect"] is not None]
    pos_cor = [r for r in pos_eval if r["positionCorrect"]]
    pos_errs = [r["positionErrorPx"] for r in rows if r["positionErrorPx"] is not None]
    pos_times = [r["positionMs"] for r in rows if r["positionMs"] is not None and r["positionStatus"] == "answered"]

    return {
        "n": n,
        "correct": len(correct),
        "accuracy": (len(correct) / n) if n else None,
        "positives": len(positives),
        "negatives": len(negatives),
        "falsePositives": len(fps),
        "falsePositiveRate": (len(fps) / len(negatives)) if negatives else None,
        "falseNegatives": len(fns),
        "falseNegativeRate": (len(fns) / len(positives)) if positives else None,
        "unknown": sum(1 for r in rows if r["decision"] == "unknown"),
        "decisionTimeouts": sum(1 for r in rows if r["decisionStatus"] == "timeout"),
        "positionTimeouts": sum(1 for r in rows if r["positionStatus"] == "timeout"),
        "interrupted": sum(1 for r in rows if r["decisionStatus"] == "interrupted" or r["positionStatus"] == "interrupted"),
        "decisionMedianMs": _safe_median(dec_times),
        "decisionMeanMs": _safe_mean(dec_times),
        "correctDecisionMedianMs": _safe_median(cor_dec_times),
        "positionEvaluatedN": len(pos_eval),
        "positionCorrect": len(pos_cor),
        "positionAccuracy": (len(pos_cor) / len(pos_eval)) if pos_eval else None,
        "positionErrorCount": len(pos_errs),
        "positionErrorMedianPx": _safe_median(pos_errs),
        "positionErrorMeanPx": _safe_mean(pos_errs),
        "positionMedianMs": _safe_median(pos_times),
    }


def summarize_tracing(rows: list[dict]) -> dict:
    n = len(rows)
    correct = [r for r in rows if r["correct"]]
    times = [r["elapsedMs"] for r in rows if r["elapsedMs"] is not None]
    cor_times = [r["elapsedMs"] for r in correct if r["elapsedMs"] is not None]
    fa_trials = sum(1 for r in rows if r["hasFalseAlarm"])
    return {
        "n": n,
        "correct": len(correct),
        "accuracy": (len(correct) / n) if n else None,
        "falseAlarmTrials": fa_trials,
        "falseAlarmRate": (fa_trials / n) if n else None,
        "distractorPickCount": sum(r["falseAlarmCount"] for r in rows),
        "unknown": sum(1 for r in rows if r["status"] == "unknown"),
        "timeouts": sum(1 for r in rows if r["status"] == "timeout"),
        "interrupted": sum(1 for r in rows if r["status"] == "interrupted"),
        "medianMs": _safe_median(times),
        "meanMs": _safe_mean(times),
        "correctMedianMs": _safe_median(cor_times),
    }


def analyze_logs(log_records: list[dict], inputs: dict, allow_duplicates: bool = False) -> dict:
    seen_participants: set[str] = set()
    entries = []
    all_rows = []
    for log in log_records:
        scored = verify_and_score_log(log, inputs)
        pid = scored["participantId"]
        if not allow_duplicates and pid in seen_participants:
            raise ValueError(f"Duplicate participant log: {pid}")
        seen_participants.add(pid)
        entries.append(scored)
        all_rows.extend(scored["rows"])

    sharing_rows = [r for r in all_rows if r["task"] == "sharing"]
    tracing_rows = [r for r in all_rows if r["task"] == "tracing"]

    by_condition = {
        "sharing": {cond: summarize_sharing([r for r in sharing_rows if r["condition"] == cond]) for cond in SHARING_CONDITIONS},
        "tracing": {cond: summarize_tracing([r for r in tracing_rows if r["condition"] == cond]) for cond in TRACING_CONDITIONS},
    }

    by_participant = []
    for entry in entries:
        p_rows = entry["rows"]
        p_sh = [r for r in p_rows if r["task"] == "sharing"]
        p_tr = [r for r in p_rows if r["task"] == "tracing"]
        by_participant.append(
            {
                "participantId": entry["participantId"],
                "group": entry["group"],
                "complete": entry["complete"],
                "observedTrials": entry["observedTrials"],
                "plannedTrials": entry["plannedTrials"],
                "sharing": summarize_sharing(p_sh),
                "tracing": summarize_tracing(p_tr),
                "sharingByCondition": {
                    cond: summarize_sharing([r for r in p_sh if r["condition"] == cond]) for cond in SHARING_CONDITIONS
                },
                "tracingByCondition": {
                    cond: summarize_tracing([r for r in p_tr if r["condition"] == cond]) for cond in TRACING_CONDITIONS
                },
            }
        )

    complete_participants = [p for p in by_participant if p["complete"]]
    paired_deltas = {
        "sharing_proposed_minus_first_fit": [],
        "sharing_proposed_minus_planar": [],
        "sharing_proposed_minus_layered": [],
        "tracing_proposed_minus_first_fit": [],
    }
    for p in complete_participants:
        sh = p["sharingByCondition"]
        tr = p["tracingByCondition"]
        if sh["proposed_25d"]["accuracy"] is not None:
            paired_deltas["sharing_proposed_minus_first_fit"].append(sh["proposed_25d"]["accuracy"] - sh["first_fit_25d"]["accuracy"])
            paired_deltas["sharing_proposed_minus_planar"].append(sh["proposed_25d"]["accuracy"] - sh["planar_2d"]["accuracy"])
            paired_deltas["sharing_proposed_minus_layered"].append(sh["proposed_25d"]["accuracy"] - sh["layered_2d"]["accuracy"])
        if tr["proposed_25d"]["accuracy"] is not None:
            paired_deltas["tracing_proposed_minus_first_fit"].append(tr["proposed_25d"]["accuracy"] - tr["first_fit_25d"]["accuracy"])

    return {
        "itemsSha256": inputs["items_sha256"],
        "datasetSha256": inputs["dataset_sha256"],
        "sessions": len(entries),
        "completeSessions": len(complete_participants),
        "groups": {str(g): sum(1 for e in entries if e["group"] == g) for g in range(4)},
        "byCondition": by_condition,
        "byParticipant": by_participant,
        "pairedMeanAccuracyDeltas": {
            k: {"n": len(v), "mean": _safe_mean(v), "median": _safe_median(v)} for k, v in paired_deltas.items()
        },
        "scoredTrials": all_rows,
    }


def write_analysis_outputs(report: dict, output: Path) -> None:
    if output.suffix.lower() == ".json":
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8", newline="\n")
        return

    output.mkdir(parents=True, exist_ok=True)
    summary_no_trials = {k: v for k, v in report.items() if k != "scoredTrials"}
    (output / "analysis_summary.json").write_text(
        json.dumps(summary_no_trials, ensure_ascii=False, indent=2) + "\n", encoding="utf-8", newline="\n"
    )

    with (output / "conditions_summary.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["task", "condition", "n", "correct", "accuracy", "falsePositiveRate", "falseAlarmRate", "positionAccuracy", "positionErrorMedianPx", "medianTimeMs"])
        for cond, stats in report["byCondition"]["sharing"].items():
            writer.writerow(["sharing", cond, stats["n"], stats["correct"], stats["accuracy"], stats["falsePositiveRate"], "", stats["positionAccuracy"], stats["positionErrorMedianPx"], stats["decisionMedianMs"]])
        for cond, stats in report["byCondition"]["tracing"].items():
            writer.writerow(["tracing", cond, stats["n"], stats["correct"], stats["accuracy"], "", stats["falseAlarmRate"], "", "", stats["medianMs"]])

    with (output / "participants_summary.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["participantId", "group", "complete", "observedTrials", "sharingAccuracy", "sharingFPR", "sharingPosErrorMedianPx", "sharingDecisionMedianMs", "tracingAccuracy", "tracingFalseAlarmRate", "tracingMedianMs"])
        for p in report["byParticipant"]:
            sh, tr = p["sharing"], p["tracing"]
            writer.writerow([p["participantId"], p["group"], p["complete"], p["observedTrials"], sh["accuracy"], sh["falsePositiveRate"], sh["positionErrorMedianPx"], sh["decisionMedianMs"], tr["accuracy"], tr["falseAlarmRate"], tr["medianMs"]])

    with (output / "trials_scored.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["participantId", "group", "trial", "key", "task", "condition", "correct", "falsePositive", "falseAlarmCount", "positionErrorPx", "decisionMs", "positionMs", "durationMs"])
        for r in report["scoredTrials"]:
            is_cor = r["decisionCorrect"] if r["task"] == "sharing" else r["correct"]
            writer.writerow([r["participantId"], r["group"], r["trial"], r["key"], r["task"], r["condition"], is_cor, r.get("falsePositive", ""), r.get("falseAlarmCount", ""), r.get("positionErrorPx", ""), r.get("decisionMs", ""), r.get("positionMs", ""), r["durationMs"]])


def collect_log_paths(paths: list[Path]) -> list[Path]:
    found = []
    for p in paths:
        if p.is_dir():
            found.extend(sorted(p.glob("*.json")))
        else:
            found.append(p)
    return found


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("logs", nargs="+", type=Path, help="participant JSON log files or directories")
    parser.add_argument("--items", type=Path, default=DEFAULT_ITEMS, help="items.json path")
    parser.add_argument("--dataset", type=Path, default=DEFAULT_DATASET, help="study dataset JSON path")
    parser.add_argument("--output", type=Path, required=True, help="output directory or .json path")
    parser.add_argument("--allow-duplicates", action="store_true", help="allow duplicate participant IDs")
    args = parser.parse_args()

    inputs = load_study_inputs(args.items, args.dataset)
    log_paths = collect_log_paths(args.logs)
    if not log_paths:
        raise ValueError("No log JSON files found.")
    logs = [json.loads(p.read_text(encoding="utf-8")) for p in log_paths]
    report = analyze_logs(logs, inputs, allow_duplicates=args.allow_duplicates)
    write_analysis_outputs(report, args.output)
    print(f"Analyzed {report['sessions']} sessions ({report['completeSessions']} complete) -> {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
