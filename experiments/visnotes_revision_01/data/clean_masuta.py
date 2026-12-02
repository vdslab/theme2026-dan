#!/usr/bin/env python3
"""Deterministic cleaning and 2D anchor embedding of masuta.csv.

Reads masuta.csv with a quote-aware CSV parser, validates encoding provenance,
repairs mojibake / Excel date conversion / variant labels, separates the four
non-data metadata rows, merges the duplicated PAX5 edge, anchors healthy
vertices from original.txt / original.json, embeds missing vertices
deterministically in 2D, orders polygon boundaries via solve_polygon_layout.starrize,
and saves cleaned_masuta.json along with full cleaning logs.
"""

from __future__ import annotations

import argparse
from collections import Counter
import csv
from hashlib import sha256
import math
from pathlib import Path
import re
import sys

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from experiments.tree_optimization_comparison_01.review_results import file_hash, overlap_pairs, read_json
from experiments.visnotes_metrics import overlap_bounds
from experiments.visnotes_revision_01.data.io_utils import write_json
from solve_polygon_layout import PolygonProblem, measure, starrize

DEFAULT_OUTPUT_DIR = Path(__file__).resolve().parent

EXPECTED_CSV_ROW_COUNT = 382
META_ROWS = {
    25: {
        "expected_col0": "No recommendation",
        "reason": "Meta recommendation bucket rather than a specific stain/biomarker",
        "col0_repaired": "No recommendation",
    },
    188: {
        "expected_col0": "See leiomyoma",
        "reason": "Cross-reference row ('See leiomyoma') rather than a stain/biomarker",
        "col0_repaired": "See leiomyoma",
    },
    189: {
        "expected_col0": "See leiomyosarcoma",
        "reason": "Cross-reference row ('See leiomyosarcoma') rather than a stain/biomarker",
        "col0_repaired": "See leiomyosarcoma",
    },
    357: {
        "expected_col0": "RCC・・Acquired cystic disease-associated renal cell carcinoma",
        "reason": "Note/header line without member columns (0 members); contains mojibake separator",
        "col0_repaired": "RCC: Acquired cystic disease-associated renal cell carcinoma",
    },
}

EDGE_LABEL_REPAIRS = {
    "Factor 竇ｧ": (
        "Factor Ⅷ",
        "mojibake_repair",
        "CP932 misinterpretation of UTF-8 0xE2 0x85 0xA7 ('Ⅷ')",
    ),
    "FUS・拾WSR1::DDIT3": (
        "FUS/EWSR1::DDIT3",
        "mojibake_repair",
        "CP932 misinterpretation of '／E' in 'FUS／EWSR1::DDIT3' as '・拾'",
    ),
    "FOS・洲OSB fusion": (
        "FOS/FOSB fusion",
        "mojibake_repair",
        "CP932 misinterpretation of '／F' in 'FOS／FOSB fusion' as '・洲'",
    ),
    "Collagen 竇｣": (
        "Collagen Ⅳ",
        "mojibake_repair",
        "CP932 misinterpretation of UTF-8 0xE2 0x85 0xA3 ('Ⅳ'); retains Roman numeral to avoid collision with row 164 'Collagen IV'",
    ),
    "SS18::SSX1・・・・": (
        "SS18::SSX1",
        "mojibake_repair",
        "Strip four unrecoverable U+30FB replacement dots after 'SS18::SSX1' (matches original.json edge 336)",
    ),
    "4-Oct": (
        "OCT-4",
        "excel_date_repair",
        "Restore Excel auto-formatted date '4-Oct' back to transcription factor 'OCT-4'",
    ),
    "ki67": (
        "Ki67",
        "variant_merge",
        "Merge lowercase edge label variant 'ki67' (row 80) into 'Ki67' (row 27)",
    ),
    "Pancytokerain": (
        "Pancytokeratin",
        "variant_merge",
        "Fix typo 'Pancytokerain' (row 29) and merge with 'Pancytokeratin' (row 348)",
    ),
    "Neuroendocline markers": (
        "Neuroendocrine markers",
        "typo_repair",
        "Fix spelling error 'Neuroendocline markers' -> 'Neuroendocrine markers' (row 52)",
    ),
}

NODE_LABEL_REPAIRS = {
    "Plasmacy繝・": (
        "Plasmacytoma",
        "mojibake_repair",
        "Repair CP932/UTF-8 mojibake suffix in row 214 PAX5 member",
    ),
    "Calcifying aponeurotic fibroma・・AF)": (
        "Calcifying aponeurotic fibroma (CAF)",
        "mojibake_repair",
        "Restore full-width '(C' lost as '・・' before 'AF)'",
    ),
    "Clrear cell carcinoma": (
        "Clear cell carcinoma",
        "variant_merge",
        "Merge typo variant 'Clrear cell carcinoma' into 'Clear cell carcinoma'",
    ),
    "Alveolar soft-part sarcoma": (
        "Alveolar soft part sarcoma",
        "variant_merge",
        "Merge hyphenation variant into 'Alveolar soft part sarcoma'",
    ),
    "inflammatory myofibroblastic tumor": (
        "Inflammatory myofibroblastic tumor",
        "variant_merge",
        "Merge lowercase variant into 'Inflammatory myofibroblastic tumor'",
    ),
    "myeloid sarcoma": (
        "Myeloid sarcoma",
        "variant_merge",
        "Merge lowercase variant into 'Myeloid sarcoma'",
    ),
    "neurofibroma": (
        "Neurofibroma",
        "variant_merge",
        "Merge lowercase variant into 'Neurofibroma'",
    ),
    "schwannoma": (
        "Schwannoma",
        "variant_merge",
        "Merge lowercase variant into 'Schwannoma'",
    ),
}

META_MEMBER_REPAIRS = {
    "Mixed teratoma?yolk sac tumour": (
        "Mixed teratoma-yolk sac tumour",
        "Replace '?' mojibake separator in separated meta row 25",
    ),
}

# Allowed non-ASCII characters in cleaned labels after verification.
ALLOWED_NON_ASCII = set("αβ／ⅣⅧ")

# Unmerged source orthography notes preserved to keep exact anchor alignment and 454-vertex count.
PRESERVED_SOURCE_VARIANTS = [
    {"variants": ["... of the probate", "... of the prostate"], "reason": "Distinct in original.json anchors and separately referenced in masuta.csv"},
    {"variants": ["Squamous cell carcinma", "Squamous cell carcinoma"], "reason": "Distinct in original.json anchors"},
    {"variants": ["Inflammatory myofibroblastic tumour", "Inflammatory myofibroblastic tumor"], "reason": "British vs US spelling preserved as distinct anchors"},
]

PARENT_ANCHOR_ALIASES = {
    "Solitary fibrous tumour (SFT)": "Solitary fibrous tumor",
    "PEComa": "PEComa (perivascular epithelioid cell tumor)",
    "well-differentiated liposarcoma": "Atypical lipomatous tumour",
}

DATE_PATTERN = re.compile(r"\b\d{1,2}-(Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec)\b", re.IGNORECASE)


def load_masuta_rows(csv_path: Path) -> tuple[list[list[str]], dict]:
    raw_bytes = csv_path.read_bytes()
    cp932_failures = []
    for line_no, line_bytes in enumerate(raw_bytes.splitlines(), 1):
        try:
            line_bytes.decode("cp932")
        except UnicodeDecodeError as exc:
            cp932_failures.append({"line": line_no, "byte_offset": exc.start, "reason": exc.reason})

    text = raw_bytes.decode("utf-8")
    rows = list(csv.reader(text.splitlines()))
    if len(rows) != EXPECTED_CSV_ROW_COUNT:
        raise ValueError(f"Expected {EXPECTED_CSV_ROW_COUNT} rows in {csv_path}, found {len(rows)}")
    encoding_info = {
        "actual_byte_encoding": "utf-8",
        "strict_cp932_failures": cp932_failures,
        "note": (
            "Raw file bytes decode strictly as UTF-8 (no BOM); strict CP932 fails on "
            "4 lines due to embedded UTF-8 Greek/Roman/punctuation bytes and pre-saved mojibake."
        ),
        "raw_sha256": sha256(raw_bytes).hexdigest(),
        "raw_row_count": len(rows),
    }
    return rows, encoding_info


def load_healthy_anchors(original_txt_path: Path, original_json_path: Path) -> tuple[dict[str, tuple[float, float]], dict]:
    txt_lines = original_txt_path.read_text(encoding="utf-8").splitlines()
    n_nodes, n_edges = map(int, txt_lines[0].split(","))
    orig_json = read_json(original_json_path)
    if len(orig_json["nodes"]) != n_nodes or len(orig_json["hyperedges"]) != n_edges:
        raise ValueError("original.txt and original.json header counts disagree")

    healthy_by_label: dict[str, tuple[float, float]] = {}
    broken_entries = []
    for idx in range(n_nodes):
        line = txt_lines[1 + idx]
        node_id_str, rest = line.split(",", 1)
        label_raw, x_str, y_str = rest.rsplit(",", 2)
        node_id = int(node_id_str)
        x, y = float(x_str), float(y_str)
        json_node = orig_json["nodes"][idx]
        if json_node["id"] != node_id or not (
            math.isclose(json_node["x"], x, rel_tol=1e-12, abs_tol=1e-12)
            and math.isclose(json_node["y"], y, rel_tol=1e-12, abs_tol=1e-12)
        ):
            raise ValueError(f"original.txt and original.json diverge at node index {idx}")

        is_broken = (
            '"' in label_raw
            or label_raw.startswith("-")
            or "AF)" in label_raw
            or label_raw == "Plasmacy"
        )
        if is_broken:
            broken_entries.append({"id": node_id, "raw_label": label_raw})
        else:
            if label_raw in healthy_by_label:
                raise ValueError(f"Unexpected duplicate healthy label in original.txt: {label_raw!r}")
            healthy_by_label[label_raw] = (x, y)

    anchor_meta = {
        "original_txt_sha256": file_hash(original_txt_path),
        "original_json_sha256": file_hash(original_json_path),
        "total_original_nodes": n_nodes,
        "broken_fragment_nodes_excluded": len(broken_entries),
        "healthy_unique_anchor_labels": len(healthy_by_label),
    }
    return healthy_by_label, anchor_meta


def clean_masuta_records(rows: list[list[str]]) -> tuple[list[dict], list[dict], list[dict]]:
    change_log: list[dict] = []
    meta_records: list[dict] = []
    preliminary_edges: list[dict] = []

    for row_num, row in enumerate(rows, 1):
        if not row or any(cell == "" or cell != cell.strip() for cell in row):
            raise ValueError(f"Unexpected empty or untrimmed cell at row {row_num}: {row!r}")
        raw_edge = row[0]
        raw_members = row[1:]

        if row_num in META_ROWS:
            spec = META_ROWS[row_num]
            if raw_edge != spec["expected_col0"]:
                raise ValueError(f"Row {row_num} expected col0 {spec['expected_col0']!r}, got {raw_edge!r}")
            repaired_members = []
            for col_idx, member in enumerate(raw_members, 1):
                if member in META_MEMBER_REPAIRS:
                    new_m, reason = META_MEMBER_REPAIRS[member]
                    repaired_members.append(new_m)
                    change_log.append({
                        "row": row_num,
                        "col": col_idx,
                        "scope": "meta_member",
                        "action": "mojibake_repair",
                        "before": member,
                        "after": new_m,
                        "reason": reason,
                    })
                else:
                    repaired_members.append(member)
            meta_records.append({
                "source_row": row_num,
                "raw_label": raw_edge,
                "repaired_label": spec["col0_repaired"],
                "reason": spec["reason"],
                "raw_member_count": len(raw_members),
                "members": repaired_members,
            })
            change_log.append({
                "row": row_num,
                "col": 0,
                "scope": "row",
                "action": "separate_meta_row",
                "before": raw_edge,
                "after": spec["col0_repaired"],
                "reason": spec["reason"],
                "member_count": len(raw_members),
            })
            continue

        edge_label = raw_edge
        if raw_edge in EDGE_LABEL_REPAIRS:
            new_edge, action, reason = EDGE_LABEL_REPAIRS[raw_edge]
            change_log.append({
                "row": row_num,
                "col": 0,
                "scope": "hyperedge_label",
                "action": action,
                "before": raw_edge,
                "after": new_edge,
                "reason": reason,
            })
            edge_label = new_edge

        cleaned_members: list[str] = []
        for col_idx, member in enumerate(raw_members, 1):
            new_member = member
            if member in NODE_LABEL_REPAIRS:
                new_member, action, reason = NODE_LABEL_REPAIRS[member]
                change_log.append({
                    "row": row_num,
                    "col": col_idx,
                    "scope": "vertex_label",
                    "action": action,
                    "before": member,
                    "after": new_member,
                    "reason": reason,
                })
            cleaned_members.append(new_member)

        # Deduplicate within edge preserving order.
        deduped = list(dict.fromkeys(cleaned_members))
        if len(deduped) != len(cleaned_members):
            removed = [m for m, c in Counter(cleaned_members).items() if c > 1]
            change_log.append({
                "row": row_num,
                "col": None,
                "scope": "hyperedge_members",
                "action": "deduplicate_within_edge",
                "edge_label": edge_label,
                "before_count": len(cleaned_members),
                "after_count": len(deduped),
                "duplicates_collapsed": removed,
                "reason": "Collapse repeated membership introduced after variant merging",
            })

        preliminary_edges.append({
            "source_rows": [row_num],
            "label": edge_label,
            "members": deduped,
        })

    # Merge duplicate hyperedge labels (specifically PAX5 rows 214 and 215).
    merged_edges: list[dict] = []
    seen_edge_pos: dict[str, int] = {}
    for entry in preliminary_edges:
        lbl = entry["label"]
        if lbl in seen_edge_pos:
            target = merged_edges[seen_edge_pos[lbl]]
            before_members = list(target["members"])
            combined = list(dict.fromkeys(before_members + entry["members"]))
            target["source_rows"].extend(entry["source_rows"])
            target["members"] = combined
            change_log.append({
                "row": entry["source_rows"][0],
                "col": 0,
                "scope": "hyperedge_merge",
                "action": "merge_duplicate_hyperedge",
                "edge_label": lbl,
                "target_row": target["source_rows"][0],
                "before_members_target": before_members,
                "added_members_from_row": entry["members"],
                "after_members": combined,
                "reason": f"Merge duplicate '{lbl}' rows ({target['source_rows'][0]}, {entry['source_rows'][0]}) preserving unique membership order",
            })
        else:
            seen_edge_pos[lbl] = len(merged_edges)
            merged_edges.append(entry)

    # Exhaustive post-cleaning audit: ensure no residual mojibake, case duplicates, or Excel dates remain.
    if len({entry["label"].lower() for entry in merged_edges}) != len(merged_edges):
        raise ValueError("Case-insensitive duplicate edge label remains after cleaning")
    all_cleaned_nodes = {m for entry in merged_edges for m in entry["members"]}
    if len({m.lower() for m in all_cleaned_nodes}) != len(all_cleaned_nodes):
        raise ValueError("Case-insensitive duplicate vertex label remains after cleaning")
    for entry in merged_edges:
        for txt in [entry["label"], *entry["members"]]:
            if "?" in txt or DATE_PATTERN.search(txt):
                raise ValueError(f"Unrepaired suspicious token in cleaned data: {txt!r}")
            bad_chars = [ch for ch in txt if ord(ch) > 127 and ch not in ALLOWED_NON_ASCII]
            if bad_chars:
                raise ValueError(f"Unrepaired non-ASCII character(s) {bad_chars!r} in {txt!r}")

    return merged_edges, meta_records, change_log


def embed_missing_vertices(
    vertex_labels: list[str],
    edges: list[dict],
    healthy_xy: dict[str, tuple[float, float]],
) -> tuple[np.ndarray, list[str], list[str], dict]:
    n = len(vertex_labels)
    idx_of = {lbl: i for i, lbl in enumerate(vertex_labels)}
    anchored = [lbl for lbl in vertex_labels if lbl in healthy_xy]
    missing = [lbl for lbl in vertex_labels if lbl not in healthy_xy]

    a_idx = [idx_of[lbl] for lbl in anchored]
    m_idx = [idx_of[lbl] for lbl in missing]

    weights = np.zeros((n, n), dtype=float)
    for edge in edges:
        ms = edge["members"]
        k = len(ms)
        if k < 2:
            continue
        w = 1.0 / (k - 1)
        for i in range(k):
            ui = idx_of[ms[i]]
            for j in range(i + 1, k):
                uj = idx_of[ms[j]]
                weights[ui, uj] += w
                weights[uj, ui] += w

    extra_anchor_xy: dict[int, tuple[float, float]] = {}
    parent_links = 0
    for lbl in missing:
        iv = idx_of[lbl]
        if "," in lbl:
            prefix = lbl.split(",", 1)[0].strip()
            target = PARENT_ANCHOR_ALIASES.get(prefix, prefix)
            if target in idx_of and target in healthy_xy:
                it = idx_of[target]
                weights[iv, it] += 3.0
                weights[it, iv] += 3.0
                parent_links += 1
            elif target in healthy_xy:
                extra_anchor_xy[iv] = healthy_xy[target]
                parent_links += 1

    x_a = np.array([healthy_xy[lbl] for lbl in anchored], dtype=float)
    l_uu = np.diag(weights[m_idx].sum(axis=1)) - weights[np.ix_(m_idx, m_idx)]
    rhs = weights[np.ix_(m_idx, a_idx)] @ x_a
    for r_i, iv in enumerate(m_idx):
        if iv in extra_anchor_xy:
            l_uu[r_i, r_i] += 3.0
            rhs[r_i] += 3.0 * np.array(extra_anchor_xy[iv], dtype=float)
    l_uu += 1e-6 * np.eye(len(m_idx))
    x_u0 = np.linalg.solve(l_uu, rhs)

    pos = np.zeros((n, 2), dtype=float)
    pos[a_idx] = x_a
    pos[m_idx] = x_u0

    golden_angle = math.pi * (3.0 - math.sqrt(5.0))
    for rank, iv in enumerate(m_idx):
        angle = rank * golden_angle
        pos[iv] += np.array([math.cos(angle), math.sin(angle)], dtype=float) * 0.08

    target_pos = pos[m_idx].copy()
    min_sep = 0.22
    for _ in range(250):
        forces = 0.15 * (target_pos - pos[m_idx])
        for r_i, iv in enumerate(m_idx):
            diffs = pos[iv] - pos
            dists = np.linalg.norm(diffs, axis=1)
            dists[iv] = math.inf
            close = dists < min_sep
            if np.any(close):
                d_c = np.maximum(dists[close], 1e-6)
                push = (min_sep - d_c)[:, None] * (diffs[close] / d_c[:, None])
                forces[r_i] += 0.6 * push.sum(axis=0)
        pos[m_idx] += 0.35 * forces

    # Verify minimum pairwise distance involving any newly embedded vertex.
    min_missing_dist = math.inf
    for iv in m_idx:
        dists = np.linalg.norm(pos[iv] - pos, axis=1)
        dists[iv] = math.inf
        min_missing_dist = min(min_missing_dist, float(dists.min()))

    # Identify any pre-existing exact coordinate collisions strictly inside original anchors.
    anchor_coord_groups: dict[tuple[float, float], list[str]] = {}
    for lbl in anchored:
        xy = (float(pos[idx_of[lbl], 0]), float(pos[idx_of[lbl], 1]))
        anchor_coord_groups.setdefault(xy, []).append(lbl)
    anchor_collisions = [grp for grp in anchor_coord_groups.values() if len(grp) > 1]

    embed_info = {
        "method": "harmonic_laplacian_with_parent_affinity_and_deterministic_repulsion",
        "anchored_count": len(anchored),
        "embedded_missing_count": len(missing),
        "parent_affinity_links": parent_links,
        "repulsion_min_sep": min_sep,
        "repulsion_iterations": 250,
        "min_distance_involving_embedded_vertex": min_missing_dist,
        "preexisting_anchor_exact_xy_collisions": anchor_collisions,
    }
    return pos, anchored, missing, embed_info


def build_cleaned_masuta(
    masuta_csv: Path = REPO_ROOT / "masuta.csv",
    original_txt: Path = REPO_ROOT / "original.txt",
    original_json: Path = REPO_ROOT / "original.json",
    output_dir: Path = DEFAULT_OUTPUT_DIR,
) -> dict:
    rows, encoding_info = load_masuta_rows(masuta_csv)
    healthy_xy, anchor_meta = load_healthy_anchors(original_txt, original_json)
    cleaned_edges, meta_records, change_log = clean_masuta_records(rows)

    # Deterministic vertex ordering: first appearance order across cleaned edges.
    vertex_labels = list(dict.fromkeys(m for edge in cleaned_edges for m in edge["members"]))
    idx_of = {lbl: i for i, lbl in enumerate(vertex_labels)}

    pos, anchored, missing, embed_info = embed_missing_vertices(vertex_labels, cleaned_edges, healthy_xy)

    nodes_out = [
        {"id": i, "label": lbl, "x": float(pos[i, 0]), "y": float(pos[i, 1])}
        for i, lbl in enumerate(vertex_labels)
    ]

    hyperedges_out = []
    for eid, edge in enumerate(cleaned_edges):
        raw_indices = [idx_of[m] for m in edge["members"]]
        ordered_indices = starrize(raw_indices, pos).tolist() if len(raw_indices) >= 3 else raw_indices
        hyperedges_out.append({
            "id": eid,
            "label": edge["label"],
            "nodes": ordered_indices,
        })

    dataset = {"nodes": nodes_out, "hyperedges": hyperedges_out}

    # Validate geometry and compute summary statistics.
    problem = PolygonProblem(dataset)
    shape_stats = measure(problem, problem.initial, reorder=False)
    overlaps = overlap_pairs(nodes_out, [e["nodes"] for e in hyperedges_out])
    bounds = overlap_bounds(len(hyperedges_out), overlaps)

    arities = Counter(len(e["nodes"]) for e in hyperedges_out)
    poly_deg = Counter(nid for e in hyperedges_out if len(e["nodes"]) >= 3 for nid in e["nodes"])
    all_deg = Counter(nid for e in hyperedges_out for nid in e["nodes"])
    top_poly_hub_id, top_poly_hub_deg = poly_deg.most_common(1)[0]
    top_all_hub_id, top_all_hub_deg = all_deg.most_common(1)[0]

    stats = {
        "vertex_count": len(nodes_out),
        "hyperedge_count": len(hyperedges_out),
        "polygon_count": sum(c for k, c in arities.items() if k >= 3),
        "binary_count": arities.get(2, 0),
        "unary_count": arities.get(1, 0),
        "max_polygon_hub": {"label": vertex_labels[top_poly_hub_id], "degree": top_poly_hub_deg},
        "max_overall_hub": {"label": vertex_labels[top_all_hub_id], "degree": top_all_hub_deg},
        "shape_metrics": shape_stats,
        "overlap_bounds": bounds,
    }

    cleaning_log_payload = {
        "source_encoding_audit": encoding_info,
        "anchor_provenance": anchor_meta,
        "embedding": embed_info,
        "preserved_source_variants": PRESERVED_SOURCE_VARIANTS,
        "missing_vertices_embedded": missing,
        "summary_stats": stats,
        "change_count": len(change_log),
        "changes": change_log,
    }
    meta_rows_payload = {
        "source_file": masuta_csv.name,
        "source_sha256": encoding_info["raw_sha256"],
        "separated_row_count": len(meta_records),
        "records": meta_records,
    }

    cleaned_path = output_dir / "cleaned_masuta.json"
    log_path = output_dir / "masuta_cleaning_log.json"
    meta_path = output_dir / "masuta_meta_rows.json"

    write_json(cleaned_path, dataset)
    write_json(log_path, cleaning_log_payload)
    write_json(meta_path, meta_rows_payload)

    return {
        "cleaned_masuta": cleaned_path,
        "cleaning_log": log_path,
        "meta_rows": meta_path,
        "stats": stats,
        "embed_info": embed_info,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    args = parser.parse_args(argv)
    result = build_cleaned_masuta(output_dir=args.output_dir)
    s = result["stats"]
    print(
        f"cleaned_masuta: V={s['vertex_count']}, E={s['hyperedge_count']} "
        f"(poly={s['polygon_count']}, bin={s['binary_count']}, una={s['unary_count']}), "
        f"invalid={s['shape_metrics']['invalid_faces']}, overlaps={s['overlap_bounds']['overlap_count']}, "
        f"dsatur={s['overlap_bounds']['dsatur_upper_bound']}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
