#!/usr/bin/env python3
"""Systematic hub and case selection for VisNotes visual refresh (WP1-WP6).

Compares deterministic First-fit (`greedy-input/deterministic/layout.json`) against
Proposed (`proj35_4dir_w10/seed-0/layout.json`) across 8 representative datasets in
`results/experiments/visnotes_final_bench_01/cases/`.

For every multi-edge vertex (hub candidate), computes:
- Span reduction rate & absolute span reduction
- Hub pillar penetration P_hub reduction (inclusive & strict interior via Shapely STRtree),
  strongly rewarding complete elimination (P_hub > 0 -> 0)
- Incident hyperedge count (sweet spot 6-12 edges for 1-hop visual legibility)
- 1-hop context edge count under unified pad=0.02

Outputs:
- results/experiments/visnotes_visual_refresh_01/selected_cases.json
- results/experiments/visnotes_visual_refresh_01/selected_cases.md
"""

from __future__ import annotations

import argparse
from collections import defaultdict
from datetime import datetime, timezone
import hashlib
from itertools import groupby
import json
import math
from pathlib import Path
import sys

from shapely import STRtree
from shapely.geometry import Point, Polygon

ROOT = Path(__file__).resolve().parents[2]
BENCH_CASES_DIR = ROOT / "results" / "experiments" / "visnotes_final_bench_01" / "cases"
DEFAULT_OUT_DIR = ROOT / "results" / "experiments" / "visnotes_visual_refresh_01"

AREA_TOLERANCE = 1e-9
PAD_NORM = 0.02

TARGET_DATASETS: tuple[dict[str, object], ...] = (
    {"name": "dblp_tvcg", "family": "public", "anonymize": False},
    {"name": "dblp_tvcg_c2_repaired", "family": "public_c2", "anonymize": False},
    {"name": "dblp_tor_2020", "family": "public", "anonymize": False},
    {"name": "cleaned_masuta_separated", "family": "masuta", "anonymize": True},
    {"name": "cleaned_masuta_separated_c2_repaired", "family": "masuta_c2", "anonymize": True},
    {"name": "organ_gynecologic", "family": "organ", "anonymize": True},
    {"name": "organ_urologic", "family": "organ", "anonymize": True},
    {"name": "organ_hematolymphoid", "family": "organ", "anonymize": True},
)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def rel_path(path: Path) -> str:
    resolved = path.resolve()
    try:
        return resolved.relative_to(ROOT.resolve()).as_posix()
    except ValueError:
        return resolved.as_posix()


def edge_ring_coords(nodes_by_id: dict, edge: dict) -> list[tuple[float, float]]:
    ring = [
        pt
        for pt, _ in groupby(
            (float(nodes_by_id[u]["x"]), float(nodes_by_id[u]["y"]))
            for u in edge["nodes"]
        )
    ]
    if len(ring) > 1 and ring[-1] == ring[0]:
        ring.pop()
    return ring


def validate_layout_pair(base_payload: dict, prop_payload: dict, dataset_name: str) -> None:
    bn, pn = base_payload["nodes"], prop_payload["nodes"]
    if len(bn) != len(pn):
        raise ValueError(f"{dataset_name}: node count mismatch {len(bn)} vs {len(pn)}")
    for a, b in zip(bn, pn):
        if a["id"] != b["id"]:
            raise ValueError(f"{dataset_name}: node ID mismatch {a['id']} vs {b['id']}")
        if not (
            math.isclose(float(a["x"]), float(b["x"]), rel_tol=1e-9, abs_tol=1e-9)
            and math.isclose(float(a["y"]), float(b["y"]), rel_tol=1e-9, abs_tol=1e-9)
        ):
            raise ValueError(f"{dataset_name}: coordinate mismatch on node {a['id']}")
    be, pe = base_payload["hyperedges"], prop_payload["hyperedges"]
    if len(be) != len(pe):
        raise ValueError(f"{dataset_name}: edge count mismatch {len(be)} vs {len(pe)}")
    for a, b in zip(be, pe):
        if a["id"] != b["id"] or a["nodes"] != b["nodes"]:
            raise ValueError(f"{dataset_name}: edge mismatch on edge {a['id']}")


def compute_overlap_violations(payload: dict, layer_map: dict) -> int:
    edges = payload["hyperedges"]
    if payload.get("overlaps") is not None:
        return sum(
            1
            for a, b in payload["overlaps"]
            if layer_map[edges[a]["id"]] == layer_map[edges[b]["id"]]
        )
    return 0


def build_face_index(nodes_by_id: dict, edges: list[dict]):
    valid_faces: list[tuple[int, Polygon]] = []
    for idx, edge in enumerate(edges):
        ring = edge_ring_coords(nodes_by_id, edge)
        if len(ring) < 3:
            continue
        poly = Polygon(ring)
        if not poly.is_valid:
            poly = poly.buffer(0)
        if poly is not None and not poly.is_empty and poly.area > AREA_TOLERANCE:
            valid_faces.append((idx, poly))
    tree = STRtree([poly for _, poly in valid_faces]) if valid_faces else None
    return valid_faces, tree


def compute_context_edge_count(
    nodes_by_id: dict,
    edges: list[dict],
    edge_bboxes: list[tuple[float, float, float, float]],
    xy_span: float,
    hub_id,
    focus_indices: list[int],
    pad_norm: float = PAD_NORM,
) -> int:
    focus_set = set(focus_indices)
    nbr_verts = {u for idx in focus_indices for u in edges[idx]["nodes"]}
    xs = [float(nodes_by_id[u]["x"]) for u in nbr_verts]
    ys = [float(nodes_by_id[u]["y"]) for u in nbr_verts]
    f_minx, f_maxx = min(xs), max(xs)
    f_miny, f_maxy = min(ys), max(ys)
    pad = pad_norm * xy_span

    ctx = 0
    for idx, edge in enumerate(edges):
        if idx in focus_set:
            continue
        if any(u in nbr_verts for u in edge["nodes"]):
            ctx += 1
            continue
        emin_x, emax_x, emin_y, emax_y = edge_bboxes[idx]
        if (
            emax_x >= f_minx - pad
            and emin_x <= f_maxx + pad
            and emax_y >= f_miny - pad
            and emin_y <= f_maxy + pad
        ):
            ctx += 1
    return ctx


def degree_legibility_score(degree: int) -> float:
    """Visual clarity score in [0, 1] peaking in the 6-12 incident edge range."""
    if 6 <= degree <= 12:
        return 1.0
    if degree < 6:
        return max(0.0, (degree - 1) / 5.0)
    if degree <= 18:
        return max(0.25, 1.0 - (degree - 12) / 10.0)
    return max(0.05, 0.25 - (degree - 18) * 0.015)


def hub_visual_score(
    degree: int,
    span_base: int,
    span_prop: int,
    p_base: int,
    p_prop: int,
    ctx_count: int,
) -> dict[str, float]:
    """Transparent composite score balancing span reduction, P_hub elimination, and legibility."""
    span_red_rate = (span_base - span_prop) / span_base if span_base > 0 else 0.0
    # 1. Span reduction component (max 40 pts; negative if span worsened)
    span_rate_pts = 32.0 * max(-1.0, min(1.0, span_red_rate))
    span_abs_pts = 8.0 * math.tanh(max(-6, min(12, span_base - span_prop)) / 4.0)
    span_pts = span_rate_pts + span_abs_pts

    # 2. P_hub penetration reduction component (max 45 pts)
    if p_base > 0 and p_prop == 0:
        # Complete elimination (>0 -> 0) gets highest reward + magnitude bonus
        pen_pts = 35.0 + 10.0 * math.tanh(p_base / 4.0)
    elif p_base > 0 and p_prop < p_base:
        p_rate = (p_base - p_prop) / p_base
        pen_pts = 24.0 * p_rate + 6.0 * math.tanh((p_base - p_prop) / 4.0)
    elif p_prop > p_base:
        pen_pts = -20.0 * math.tanh((p_prop - p_base) / 2.0)
    else:
        # Both 0 (neutral) or unchanged >0 (slight penalty if still penetrating)
        pen_pts = 0.0 if p_base == 0 else -5.0 * math.tanh(p_base / 3.0)

    # 3. Incident edge legibility component (max 25 pts, peak at 6-12 edges)
    deg_pts = 25.0 * degree_legibility_score(degree)

    # 4. Mild context density sanity bonus (prefer non-trivial context without extreme clutter)
    if 3 <= ctx_count <= 45:
        ctx_pts = 5.0
    elif ctx_count < 3:
        ctx_pts = 1.5 * ctx_count
    else:
        ctx_pts = max(0.0, 5.0 - (ctx_count - 45) * 0.05)

    total = span_pts + pen_pts + deg_pts + ctx_pts
    return {
        "total": round(total, 3),
        "span_component": round(span_pts, 3),
        "penetration_component": round(pen_pts, 3),
        "degree_component": round(deg_pts, 3),
        "context_component": round(ctx_pts, 3),
    }


def analyze_dataset(spec: dict[str, object]) -> dict:
    name = str(spec["name"])
    family = str(spec["family"])
    anonymize = bool(spec["anonymize"])

    base_path = BENCH_CASES_DIR / name / "greedy-input" / "deterministic" / "layout.json"
    prop_path = BENCH_CASES_DIR / name / "proj35_4dir_w10" / "seed-0" / "layout.json"
    base_payload = json.loads(base_path.read_text(encoding="utf-8-sig"))
    prop_payload = json.loads(prop_path.read_text(encoding="utf-8-sig"))
    validate_layout_pair(base_payload, prop_payload, name)

    nodes = prop_payload["nodes"]
    edges = prop_payload["hyperedges"]
    nodes_by_id = {n["id"]: n for n in nodes}
    base_layers = {e["id"]: int(e["layer"]) for e in base_payload["hyperedges"]}
    prop_layers = {e["id"]: int(e["layer"]) for e in prop_payload["hyperedges"]}

    v_base = compute_overlap_violations(base_payload, base_layers)
    v_prop = compute_overlap_violations(prop_payload, prop_layers)
    if v_base != 0 or v_prop != 0:
        raise ValueError(f"{name}: overlap violation detected (base={v_base}, prop={v_prop})")

    all_xs = [float(n["x"]) for n in nodes]
    all_ys = [float(n["y"]) for n in nodes]
    xy_span = max(max(all_xs) - min(all_xs), max(all_ys) - min(all_ys)) or 1.0

    edge_bboxes: list[tuple[float, float, float, float]] = []
    incident: dict[object, list[int]] = defaultdict(list)
    for idx, edge in enumerate(edges):
        exs = [float(nodes_by_id[u]["x"]) for u in edge["nodes"]]
        eys = [float(nodes_by_id[u]["y"]) for u in edge["nodes"]]
        edge_bboxes.append((min(exs), max(exs), min(eys), max(eys)))
        for u in set(edge["nodes"]):
            incident[u].append(idx)

    valid_faces, tree = build_face_index(nodes_by_id, edges)
    face_edge_set = {f_idx for f_idx, _ in valid_faces}

    b_base = 0
    b_prop = 0
    p_global_base = 0
    p_global_prop = 0
    p_strict_global_base = 0
    p_strict_global_prop = 0

    candidates: list[dict] = []

    for node in nodes:
        vid = node["id"]
        inc = incident.get(vid, [])
        deg = len(inc)
        if deg < 2:
            continue

        b_zs = [base_layers[edges[i]["id"]] for i in inc]
        p_zs = [prop_layers[edges[i]["id"]] for i in inc]
        b_lo, b_hi = min(b_zs), max(b_zs)
        p_lo, p_hi = min(p_zs), max(p_zs)
        span_base = b_hi - b_lo
        span_prop = p_hi - p_lo
        b_base += span_base
        b_prop += span_prop

        p_inc_base = p_str_base = 0
        p_inc_prop = p_str_prop = 0
        if tree is not None and (span_base > 0 or span_prop > 0):
            inc_set = set(inc)
            hits = tree.query(Point(float(node["x"]), float(node["y"])), predicate="within")
            for pos in hits:
                f_idx = valid_faces[int(pos)][0]
                if f_idx in inc_set:
                    continue
                eid = edges[f_idx]["id"]
                if span_base > 0:
                    fz_b = base_layers[eid]
                    if b_lo <= fz_b <= b_hi:
                        p_inc_base += 1
                        if b_lo < fz_b < b_hi:
                            p_str_base += 1
                if span_prop > 0:
                    fz_p = prop_layers[eid]
                    if p_lo <= fz_p <= p_hi:
                        p_inc_prop += 1
                        if p_lo < fz_p < p_hi:
                            p_str_prop += 1

        p_global_base += p_inc_base
        p_global_prop += p_inc_prop
        p_strict_global_base += p_str_base
        p_strict_global_prop += p_str_prop

        ctx_count = compute_context_edge_count(
            nodes_by_id, edges, edge_bboxes, xy_span, vid, inc, pad_norm=PAD_NORM
        )
        poly_deg = sum(1 for i in inc if i in face_edge_set)
        span_red_pct = round((span_base - span_prop) / span_base * 100.0, 2) if span_base > 0 else 0.0
        p_red_pct = round((p_inc_base - p_inc_prop) / p_inc_base * 100.0, 2) if p_inc_base > 0 else None
        score = hub_visual_score(deg, span_base, span_prop, p_inc_base, p_inc_prop, ctx_count)

        raw_label = str(node.get("label") or node.get("name") or vid)
        display_label = f"V_{vid}" if anonymize else raw_label

        candidates.append(
            {
                "vertex_id": vid,
                "display_label": display_label,
                "degree": deg,
                "polygon_degree": poly_deg,
                "in_optimal_degree_range_6_12": 6 <= deg <= 12,
                "context_edges_pad002": ctx_count,
                "span_baseline": span_base,
                "span_proposed": span_prop,
                "span_reduction": span_base - span_prop,
                "span_reduction_pct": span_red_pct,
                "layers_baseline": [b_lo, b_hi],
                "layers_proposed": [p_lo, p_hi],
                "p_hub_baseline": p_inc_base,
                "p_hub_proposed": p_inc_prop,
                "p_hub_reduction": p_inc_base - p_inc_prop,
                "p_hub_reduction_pct": p_red_pct,
                "p_hub_strict_baseline": p_str_base,
                "p_hub_strict_proposed": p_str_prop,
                "p_hub_cleared_to_zero": bool(p_inc_base > 0 and p_inc_prop == 0),
                "score": score["total"],
                "score_breakdown": score,
            }
        )

    candidates.sort(
        key=lambda c: (
            -c["score"],
            -int(c["p_hub_cleared_to_zero"]),
            -c["p_hub_reduction"],
            -c["span_reduction_pct"],
            -c["degree"],
            str(c["vertex_id"]),
        )
    )

    # Also capture notable reference vertices (e.g., V103 for dblp_tvcg, V90 for masuta)
    ref_ids = {103, 90}
    reference_hubs = [c for c in candidates if c["vertex_id"] in ref_ids]

    k_base = len(set(base_layers.values()))
    k_prop = len(set(prop_layers.values()))
    max_layer_base = max(base_layers.values()) if base_layers else 0
    max_layer_prop = max(prop_layers.values()) if prop_layers else 0

    b_red_pct = round((b_base - b_prop) / b_base * 100.0, 2) if b_base > 0 else 0.0
    p_glob_red_pct = round((p_global_base - p_global_prop) / p_global_base * 100.0, 2) if p_global_base > 0 else 0.0

    # Cross-check against saved report.json if available
    crosscheck = {}
    for tag, rpath, exp_k, exp_b, exp_p in (
        ("baseline", base_path.parent / "report.json", k_base, b_base, p_global_base),
        ("proposed", prop_path.parent / "report.json", k_prop, b_prop, p_global_prop),
    ):
        if rpath.exists():
            rep = json.loads(rpath.read_text(encoding="utf-8-sig"))
            m = rep.get("metrics", {})
            checks = {}
            if "used_layer_count" in m:
                checks["K_match"] = m["used_layer_count"] == exp_k
            if "pillar_length" in m:
                checks["B_match"] = m["pillar_length"] == exp_b
            if "pillar_penetration_count" in m:
                checks["P_match"] = m["pillar_penetration_count"] == exp_p
            crosscheck[tag] = checks

    return {
        "dataset": name,
        "family": family,
        "anonymize_required": anonymize,
        "sources": {
            "baseline": {"path": rel_path(base_path), "sha256": sha256_file(base_path)},
            "proposed": {"path": rel_path(prop_path), "sha256": sha256_file(prop_path)},
        },
        "global_metrics": {
            "nodes": len(nodes),
            "hyperedges": len(edges),
            "valid_polygons": len(valid_faces),
            "K_baseline": k_base,
            "K_proposed": k_prop,
            "max_layer_baseline": max_layer_base,
            "max_layer_proposed": max_layer_prop,
            "B_baseline": b_base,
            "B_proposed": b_prop,
            "B_reduction_pct": b_red_pct,
            "P_global_baseline": p_global_base,
            "P_global_proposed": p_global_prop,
            "P_global_reduction_pct": p_glob_red_pct,
            "P_strict_global_baseline": p_strict_global_base,
            "P_strict_global_proposed": p_strict_global_prop,
            "overlap_violations_baseline": v_base,
            "overlap_violations_proposed": v_prop,
            "report_crosscheck": crosscheck,
        },
        "candidate_summary": {
            "total_multi_edge_vertices": len(candidates),
            "vertices_with_deg_6_to_12": sum(1 for c in candidates if c["in_optimal_degree_range_6_12"]),
            "vertices_with_p_hub_cleared_to_zero": sum(1 for c in candidates if c["p_hub_cleared_to_zero"]),
            "vertices_with_deg_6_to_12_and_p_cleared": sum(
                1 for c in candidates if c["in_optimal_degree_range_6_12"] and c["p_hub_cleared_to_zero"]
            ),
        },
        "top_hubs": candidates[:10],
        "reference_hubs": reference_hubs,
    }


def pick_recommended_roles(results_by_name: dict[str, dict]) -> dict[str, dict]:
    """Recommend concrete dataset + hub pairs for each paper figure and comparison slot."""
    def best_of(ds_name: str) -> dict:
        top = results_by_name[ds_name]["top_hubs"][0]
        return {
            "dataset": ds_name,
            "anonymize": results_by_name[ds_name]["anonymize_required"],
            "vertex_id": top["vertex_id"],
            "display_label": top["display_label"],
            "degree": top["degree"],
            "span_baseline": top["span_baseline"],
            "span_proposed": top["span_proposed"],
            "span_reduction_pct": top["span_reduction_pct"],
            "p_hub_baseline": top["p_hub_baseline"],
            "p_hub_proposed": top["p_hub_proposed"],
            "p_hub_cleared_to_zero": top["p_hub_cleared_to_zero"],
            "score": top["score"],
            "sources": results_by_name[ds_name]["sources"],
        }

    # Compare public datasets for primary Fig. 1 teaser (prefer C2-repaired DBLP TVCG if strong)
    public_candidates = [best_of("dblp_tvcg_c2_repaired"), best_of("dblp_tvcg"), best_of("dblp_tor_2020")]
    best_public_c2 = best_of("dblp_tvcg_c2_repaired")
    best_public_any = max(public_candidates, key=lambda r: r["score"])

    # Compare organ subgraphs for Fig. 4 gallery
    organ_candidates = [best_of("organ_gynecologic"), best_of("organ_urologic"), best_of("organ_hematolymphoid")]
    best_organ = max(organ_candidates, key=lambda r: r["score"])

    return {
        "primary_public_c2_teaser": best_public_c2,
        "best_overall_public": best_public_any,
        "secondary_public_dblp_tvcg": best_of("dblp_tvcg"),
        "secondary_public_dblp_tor_2020": best_of("dblp_tor_2020"),
        "high_layer_anonymized_c2": best_of("cleaned_masuta_separated_c2_repaired"),
        "high_layer_anonymized_raw": best_of("cleaned_masuta_separated"),
        "best_organ_subgraph": best_organ,
        "organ_gallery": {
            "organ_gynecologic": best_of("organ_gynecologic"),
            "organ_urologic": best_of("organ_urologic"),
            "organ_hematolymphoid": best_of("organ_hematolymphoid"),
        },
    }


def render_markdown(payload: dict) -> str:
    lines: list[str] = []
    lines.append("# VisNotes Visual Refresh — Representative Case & Hub Selection")
    lines.append("")
    lines.append(f"- Generated (UTC): `{payload['generated_utc']}`")
    lines.append("- Baseline: `greedy-input/deterministic/layout.json`")
    lines.append("- Proposed: `proj35_4dir_w10/seed-0/layout.json`")
    lines.append("- Ranking criteria: Span reduction rate + absolute reduction (max 40 pts), $P_{\\mathrm{hub}}$ elimination $>0 \\to 0$ & reduction (max 45 pts), incident edge legibility sweet spot 6–12 edges (max 25 pts), 1-hop context sanity under `pad=0.02` (max 5 pts).")
    lines.append("")
    lines.append("## Recommended Selections by Role")
    lines.append("")
    lines.append("| Role | Dataset | Hub ID | Label | Deg | Span (FF → Prop, Δ%) | $P_{\\mathrm{hub}}$ (FF → Prop) | Score | Anon |")
    lines.append("| --- | --- | ---: | --- | ---: | --- | --- | ---: | --- |")
    for role, rec in payload["recommended_roles"].items():
        if role == "organ_gallery":
            continue
        lines.append(
            f"| `{role}` | `{rec['dataset']}` | `V{rec['vertex_id']}` | {rec['display_label']} | {rec['degree']} | "
            f"{rec['span_baseline']} → {rec['span_proposed']} (-{rec['span_reduction_pct']:.1f}%) | "
            f"{rec['p_hub_baseline']} → {rec['p_hub_proposed']} | {rec['score']:.1f} | "
            f"{'Yes' if rec['anonymize'] else 'No'} |"
        )
    lines.append("")
    lines.append("## Global Dataset Summary (First-fit vs Proposed)")
    lines.append("")
    lines.append("| Dataset | V | E | K (FF → Prop) | B (FF → Prop, Δ%) | Global $P(z)$ (FF → Prop, Δ%) | Deg 6–12 & $P_{\\mathrm{hub}} > 0 \\to 0$ |")
    lines.append("| --- | ---: | ---: | --- | --- | --- | ---: |")
    for ds in payload["datasets"]:
        g = ds["global_metrics"]
        cs = ds["candidate_summary"]
        lines.append(
            f"| `{ds['dataset']}` | {g['nodes']} | {g['hyperedges']} | "
            f"{g['K_baseline']} → {g['K_proposed']} | "
            f"{g['B_baseline']:,} → {g['B_proposed']:,} (-{g['B_reduction_pct']:.1f}%) | "
            f"{g['P_global_baseline']:,} → {g['P_global_proposed']:,} (-{g['P_global_reduction_pct']:.1f}%) | "
            f"{cs['vertices_with_deg_6_to_12_and_p_cleared']} |"
        )
    lines.append("")
    lines.append("## Top-5 Candidate Hubs per Dataset")
    lines.append("")
    for ds in payload["datasets"]:
        lines.append(f"### `{ds['dataset']}` (anonymize={ds['anonymize_required']})")
        lines.append("")
        lines.append("| Rank | Hub ID | Label | Deg | Ctx (`pad=0.02`) | Span (FF → Prop, Δ%) | Layers (FF → Prop) | $P_{\\mathrm{hub}}$ (FF → Prop) | Score |")
        lines.append("| ---: | ---: | --- | ---: | ---: | --- | --- | --- | ---: |")
        for rank, hub in enumerate(ds["top_hubs"][:5], start=1):
            lb = f"L{hub['layers_baseline'][0]}–L{hub['layers_baseline'][1]}"
            lp = f"L{hub['layers_proposed'][0]}–L{hub['layers_proposed'][1]}"
            lines.append(
                f"| {rank} | `V{hub['vertex_id']}` | {hub['display_label']} | {hub['degree']} | {hub['context_edges_pad002']} | "
                f"{hub['span_baseline']} → {hub['span_proposed']} (-{hub['span_reduction_pct']:.1f}%) | "
                f"{lb} → {lp} | {hub['p_hub_baseline']} → {hub['p_hub_proposed']} | {hub['score']:.1f} |"
            )
        if ds["reference_hubs"]:
            lines.append("")
            lines.append("Reference hubs (previously used V103/V90):")
            for hub in ds["reference_hubs"]:
                lines.append(
                    f"- `V{hub['vertex_id']}` ({hub['display_label']}): deg={hub['degree']}, "
                    f"span={hub['span_baseline']}→{hub['span_proposed']} (-{hub['span_reduction_pct']:.1f}%), "
                    f"P_hub={hub['p_hub_baseline']}→{hub['p_hub_proposed']}, score={hub['score']:.1f}"
                )
        lines.append("")
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Rank representative hubs across VisNotes benchmark datasets.")
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    args = parser.parse_args(argv)

    datasets_out = [analyze_dataset(spec) for spec in TARGET_DATASETS]
    by_name = {d["dataset"]: d for d in datasets_out}
    recommended = pick_recommended_roles(by_name)

    payload = {
        "experiment_id": "visnotes_visual_refresh_01",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "baseline_condition": "greedy-input/deterministic",
        "proposed_condition": "proj35_4dir_w10/seed-0",
        "pad_norm": PAD_NORM,
        "recommended_roles": recommended,
        "datasets": datasets_out,
    }

    args.out_dir.mkdir(parents=True, exist_ok=True)
    json_path = args.out_dir / "selected_cases.json"
    md_path = args.out_dir / "selected_cases.md"
    json_path.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    md_path.write_text(render_markdown(payload), encoding="utf-8")
    print(f"Wrote {rel_path(json_path)} and {rel_path(md_path)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
