#!/usr/bin/env python3
"""Generate clean pathology hypergraph datasets strictly from masuta.csv only.

Policy:
  - ZERO dependency on original.json or original.txt (neither memberships nor XY
    coordinate anchors are read or referenced).
  - Deterministically cleans masuta.csv (UTF-8 / CP932 audit, quote-aware CSV
    parsing, mojibake / Excel-date / spelling-variant repairs, 4 non-data meta
    row separations, duplicated PAX5 merge).
  - Generates a reproducible 2D initial layout using bipartite Graphviz `sfdp`
    (with deterministic spectral layout fallback when `sfdp` is unavailable),
    enforces a strict positive minimum vertex distance, orders every >=3-vertex
    hyperedge via `safe_starrize`, and repairs any remaining invalid/degenerate
    faces so all output polygons have zero self-intersections and positive area.
  - Extracts organ-specific subgraphs (`organ_urologic_from_csv.json`,
    `organ_gynecologic_from_csv.json`) directly from the newly generated
    `masuta_from_csv.json` (preserving its fresh XY coordinates).
  - Writes outputs and SHA-256 manifest under:
      results/experiments/visnotes_ab_comparison_01/data/
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from datetime import datetime, timezone
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import re
import sys
from types import SimpleNamespace

THREAD_LIMITS = {
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "BLIS_NUM_THREADS": "1",
    "NUMEXPR_NUM_THREADS": "1",
}
os.environ.update(THREAD_LIMITS)

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh
from scipy.spatial import cKDTree

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from experiments.free_xy_coopt_01.coopt_v2 import _repair_any_invalid_faces, safe_starrize
from experiments.free_xy_coopt_01.metrics_and_bounds import (
    compute_xy_scales,
    diagnose_overlaps_and_bounds,
    inspect_polygon_validity,
    sha256_file,
)
from experiments.visnotes_metrics import overlap_bounds
from polygon_layout.polygon_paper import find_sfdp, hu_layout
from solve_layers_compact import extract_overlaps_strtree
from solve_polygon_layout import PolygonProblem, measure

DEFAULT_CSV_PATH = REPO_ROOT / "masuta.csv"
DEFAULT_OUTPUT_DIR = REPO_ROOT / "results" / "experiments" / "visnotes_ab_comparison_01" / "data"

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
        "CP932 misinterpretation of UTF-8 0xE2 0x85 0xA3 ('Ⅳ'); retains Roman numeral distinct from 'Collagen IV'",
    ),
    "SS18::SSX1・・・・": (
        "SS18::SSX1",
        "mojibake_repair",
        "Strip four unrecoverable U+30FB replacement dots after 'SS18::SSX1'",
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

ALLOWED_NON_ASCII = set("αβ／ⅣⅧ")
DATE_PATTERN = re.compile(r"\b\d{1,2}-(Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec)\b", re.IGNORECASE)

ORGAN_SUBGRAPH_RULES = {
    "Urologic": {
        "filename": "organ_urologic_from_csv.json",
        "description": "Renal, urothelial, bladder, prostatic, urachal, and pediatric kidney neoplasms.",
        "include": (
            "renal",
            "kidney",
            "urothelial",
            "bladder",
            "prostat",
            "probate",
            "urachal",
            "nephro",
            "wilms",
            "juxtaglomerular",
            "oncocytoma",
            "mesoblastic",
            "collecting duct",
            "chromophobe",
            "renomedullary",
            "angiomyolipoma",
            "mest-k",
            "orti",
            "ccsk",
            "skene",
        ),
        "exclude": (),
    },
    "Gynecologic": {
        "filename": "organ_gynecologic_from_csv.json",
        "description": "Endometrial, uterine, cervical/endocervical, ovarian, sex cord-stromal, and gynecologic germ cell tumors.",
        "include": (
            "endometr",
            "ovari",
            "endocervic",
            "uterine",
            "serous",
            "brenner",
            "granulosa",
            "thecoma",
            "sex cord",
            "steroid cell",
            "gonadoblastoma",
            "dysgerminoma",
            "wolffian",
            "seromucinous",
            "adenosarcoma",
            "squamous intraepithelial",
            "tuboendometrioid",
            "mucinous borderline",
            "microcystic stromal",
            "sclerosing stromal",
            "signet-ring stromal",
            "sertoli",
            "leydig",
            "mesonephric",
            "adenoid basal carcinoma",
            "glassy cell carcinoma",
            "choriocarcinoma",
        ),
        "exclude": (),
    },
}


def write_json_canonical(path: Path, payload: dict) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(payload, ensure_ascii=False, allow_nan=False, indent=2) + "\n"
    data = text.encode("utf-8")
    path.write_bytes(data)
    return sha256(data).hexdigest()


def load_masuta_csv(csv_path: Path) -> tuple[list[list[str]], dict]:
    """Decode masuta.csv deterministically with Shift-JIS/UTF-8 audit and quote-aware CSV parsing."""
    raw_bytes = csv_path.read_bytes()
    cp932_failures = []
    for line_no, line_bytes in enumerate(raw_bytes.splitlines(), 1):
        try:
            line_bytes.decode("cp932")
        except UnicodeDecodeError as exc:
            cp932_failures.append({"line": line_no, "byte_offset": exc.start, "reason": exc.reason})

    actual_encoding = "utf-8"
    try:
        text = raw_bytes.decode("utf-8-sig")
        if raw_bytes.startswith(b"\xef\xbb\xbf"):
            actual_encoding = "utf-8-sig"
    except UnicodeDecodeError:
        text = raw_bytes.decode("cp932")
        actual_encoding = "cp932"

    rows = list(csv.reader(text.splitlines()))
    if len(rows) != EXPECTED_CSV_ROW_COUNT:
        raise ValueError(f"Expected {EXPECTED_CSV_ROW_COUNT} rows in {csv_path}, found {len(rows)}")

    encoding_info = {
        "actual_byte_encoding": actual_encoding,
        "strict_cp932_failure_count": len(cp932_failures),
        "strict_cp932_failures": cp932_failures,
        "raw_sha256": sha256(raw_bytes).hexdigest(),
        "raw_row_count": len(rows),
    }
    return rows, encoding_info


def clean_masuta_records(rows: list[list[str]]) -> tuple[list[dict], list[dict], list[dict]]:
    """Apply deterministic label repairs, meta-row separation, and PAX5 deduplication."""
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
                "reason": f"Merge duplicate '{lbl}' rows ({target['source_rows'][0]}, {entry['source_rows'][0]})",
            })
        else:
            seen_edge_pos[lbl] = len(merged_edges)
            merged_edges.append(entry)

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


def _spectral_bipartite_layout(n_nodes: int, members_list: list[list[int]]) -> np.ndarray:
    """Deterministic component-wise spectral layout fallback (no external binaries required)."""
    adj: list[set[int]] = [set() for _ in range(n_nodes)]
    for mem in members_list:
        for u in mem:
            for v in mem:
                if u != v:
                    adj[u].add(v)

    seen = [False] * n_nodes
    comps: list[list[int]] = []
    for i in range(n_nodes):
        if seen[i]:
            continue
        stack = [i]
        seen[i] = True
        comp: list[int] = []
        while stack:
            u = stack.pop()
            comp.append(u)
            for v in sorted(adj[u]):
                if not seen[v]:
                    seen[v] = True
                    stack.append(v)
        comps.append(sorted(comp))
    comps.sort(key=lambda c: (-len(c), c[0]))

    xy = np.zeros((n_nodes, 2), dtype=float)
    placed_x = 0.0
    for c_idx, comp in enumerate(comps):
        k = len(comp)
        if k == 1:
            local = np.zeros((1, 2), dtype=float)
        elif k <= 3:
            ang = np.linspace(0.0, 2.0 * math.pi, k, endpoint=False)
            local = np.column_stack([np.cos(ang), np.sin(ang)])
        else:
            local_map = {u: idx for idx, u in enumerate(comp)}
            rows_idx, cols_idx, vals = [], [], []
            for mem in members_list:
                in_c = [local_map[u] for u in mem if u in local_map]
                if len(in_c) < 2:
                    continue
                w = 1.0 / (len(in_c) - 1)
                for a_i in range(len(in_c)):
                    ua = in_c[a_i]
                    for b_i in range(a_i + 1, len(in_c)):
                        ub = in_c[b_i]
                        rows_idx.extend([ua, ub])
                        cols_idx.extend([ub, ua])
                        vals.extend([w, w])
            wmat = sparse.csr_matrix((vals, (rows_idx, cols_idx)), shape=(k, k), dtype=float)
            deg = np.asarray(wmat.sum(axis=1)).ravel()
            inv_sqrt = np.where(deg > 1e-12, 1.0 / np.sqrt(np.maximum(deg, 1e-12)), 0.0)
            d_inv = sparse.diags(inv_sqrt)
            lap = sparse.eye(k, format="csr") - d_inv @ wmat @ d_inv
            if k <= 12:
                evals, evecs = np.linalg.eigh(lap.toarray())
                order = np.argsort(evals)
                coords = evecs[:, order[1:3]]
            else:
                v0 = np.linspace(1.0, 2.0, k, dtype=float)
                evals, evecs = eigsh(lap, k=min(3, k - 1), which="SM", v0=v0, tol=1e-8)
                order = np.argsort(evals)
                coords = evecs[:, order[1:3]]
            # Canonical sign fixing for strict determinism
            for col in range(2):
                pivot = int(np.argmax(np.abs(coords[:, col])))
                if coords[pivot, col] < 0.0:
                    coords[:, col] *= -1.0
            local = coords.astype(float)
            span = max(float(np.ptp(local[:, 0])), float(np.ptp(local[:, 1])), 1e-9)
            local = (local - local.mean(axis=0)) / span * math.sqrt(float(k))

        lo = local.min(axis=0)
        hi = local.max(axis=0)
        w_box = max(float(hi[0] - lo[0]), 0.6)
        if c_idx == 0:
            shift = np.array([0.0, 0.0])
            placed_x = float(hi[0]) + 1.5
        else:
            shift = np.array([placed_x - float(lo[0]), 0.0])
            placed_x += w_box + 1.5
        for loc_i, u in enumerate(comp):
            xy[u] = local[loc_i] + shift
    return xy


def _enforce_min_vertex_distance(xy_norm: np.ndarray, min_sep: float, max_iters: int = 240) -> np.ndarray:
    """Deterministically push apart vertex pairs closer than `min_sep` in normalized coordinates."""
    pts = xy_norm.copy()
    n = len(pts)
    if n < 2:
        return pts
    golden = math.pi * (3.0 - math.sqrt(5.0))
    for step in range(max_iters):
        tree = cKDTree(pts)
        pairs = sorted(tree.query_pairs(r=min_sep))
        if not pairs:
            break
        disp = np.zeros_like(pts)
        for u, v in pairs:
            diff = pts[v] - pts[u]
            d = float(math.hypot(diff[0], diff[1]))
            if d < 1e-12:
                ang = ((u * 31 + v * 17 + step) % 360) * golden
                ux, uy = math.cos(ang), math.sin(ang)
            else:
                ux, uy = diff[0] / d, diff[1] / d
            push = 0.52 * (min_sep - d)
            disp[u, 0] -= push * ux
            disp[u, 1] -= push * uy
            disp[v, 0] += push * ux
            disp[v, 1] += push * uy
        pts += disp
    return pts


def compute_fresh_2d_layout(
    n_nodes: int,
    members_raw: list[list[int]],
    *,
    seed: int = 0,
    layout_method: str = "auto",
    sfdp_path: str | None = None,
    target_span: float = 100.0,
    min_sep_norm: float = 3.0e-3,
) -> tuple[np.ndarray, list[np.ndarray], dict]:
    """Generate a reproducible 2D layout strictly from hypergraph incidence (no original.json)."""
    if layout_method not in ("auto", "sfdp", "spectral"):
        raise ValueError(f"Unsupported layout_method: {layout_method!r}")

    prob_stub = SimpleNamespace(
        n=n_nodes,
        members=[np.asarray(m, dtype=int) for m in members_raw],
    )
    used_method = ""
    layout_meta: dict = {"seed": int(seed)}

    if layout_method in ("auto", "sfdp"):
        try:
            exe = find_sfdp(sfdp_path)
            xy_all, hu_meta = hu_layout(prob_stub, seed=seed, representation="bipartite", executable=exe)
            xy = np.asarray(xy_all[:n_nodes], dtype=float)
            used_method = "sfdp_bipartite"
            layout_meta["hu_meta"] = hu_meta
        except Exception as exc:
            if layout_method == "sfdp":
                raise
            xy = _spectral_bipartite_layout(n_nodes, members_raw)
            used_method = "spectral_bipartite_fallback"
            layout_meta["sfdp_fallback_reason"] = str(exc)
    else:
        xy = _spectral_bipartite_layout(n_nodes, members_raw)
        used_method = "spectral_bipartite"

    lo = xy.min(axis=0)
    hi = xy.max(axis=0)
    span = max(float(hi[0] - lo[0]), float(hi[1] - lo[1]), 1e-9)
    center = 0.5 * (lo + hi)
    xy_norm = (xy - center) / span

    # Guarantee strictly separated vertex positions before polygon ring ordering.
    xy_norm = _enforce_min_vertex_distance(xy_norm, min_sep=min_sep_norm)

    members = [np.asarray(m, dtype=int) for m in members_raw]
    face_indices = [ei for ei, m in enumerate(members) if len(set(m.tolist())) >= 3]
    for fi in face_indices:
        members[fi] = safe_starrize(members[fi], xy_norm, min_area=1e-12)

    xy_norm, members = _repair_any_invalid_faces(
        xy_norm,
        members,
        face_indices,
        d_min=min_sep_norm,
    )

    # Re-normalize cleanly to target_span centered at (0, 0).
    lo2 = xy_norm.min(axis=0)
    hi2 = xy_norm.max(axis=0)
    span2 = max(float(hi2[0] - lo2[0]), float(hi2[1] - lo2[1]), 1e-9)
    center2 = 0.5 * (lo2 + hi2)
    xy_world = (xy_norm - center2) / span2 * float(target_span)

    dmin_world = float(cKDTree(xy_world).query(xy_world, k=2)[0][:, 1].min()) if n_nodes >= 2 else 0.0
    layout_meta.update({
        "method_used": used_method,
        "target_span": float(target_span),
        "min_sep_norm": float(min_sep_norm),
        "achieved_min_vertex_distance": dmin_world,
    })
    return xy_world, members, layout_meta


def _summarize_dataset(path: Path, data: dict) -> dict:
    """Compute structural, overlap, K, 0-shared ratio, and 2D validity summary."""
    poly_info = inspect_polygon_validity(data)
    if poly_info["invalid_or_self_crossing"] != 0 or poly_info["pinched_or_degenerate"] != 0:
        raise RuntimeError(
            f"Generated dataset {path.name} failed polygon validity: "
            f"invalid={poly_info['invalid_or_self_crossing']}, pinched={poly_info['pinched_or_degenerate']}"
        )
    prob = PolygonProblem(data)
    shape = measure(prob, prob.initial, reorder=False)
    if shape["invalid_faces"] != 0 or shape["degenerate_faces"] != 0:
        raise RuntimeError(f"Generated dataset {path.name} has invalid/degenerate faces: {shape}")
    if len(data["nodes"]) >= 2 and (shape["minimum_node_distance"] or 0.0) <= 0.0:
        raise RuntimeError(f"Generated dataset {path.name} has zero minimum_node_distance")

    overlaps = extract_overlaps_strtree(data)
    bounds = overlap_bounds(len(data["hyperedges"]), overlaps)
    edge_sets = [set(e["nodes"]) for e in data["hyperedges"]]
    ov_0 = sum(1 for a, b in overlaps if not (edge_sets[a] & edge_sets[b]))
    ov_total = len(overlaps)
    zero_shared_ratio = float(ov_0 / ov_total) if ov_total > 0 else 0.0

    arities = Counter(len(e["nodes"]) for e in data["hyperedges"])
    diag = diagnose_overlaps_and_bounds(data)
    scales = compute_xy_scales(data)

    return {
        "file": path.name,
        "sha256": sha256_file(path),
        "vertex_count": len(data["nodes"]),
        "hyperedge_count": len(data["hyperedges"]),
        "polygon_count": sum(c for k, c in arities.items() if k >= 3),
        "binary_count": arities.get(2, 0),
        "unary_count": arities.get(1, 0),
        "overlaps_total": ov_total,
        "overlaps_0_shared": ov_0,
        "zero_shared_ratio": round(zero_shared_ratio, 4),
        "clique_lower_bound": int(bounds["clique_lower_bound"]),
        "dsatur_K": int(bounds["dsatur_upper_bound"]),
        "topo_lower_bound_summary": diag["summary"],
        "scales": {
            "xy_span": scales["xy_span"],
            "core_span_q5_95": scales["core_span_q5_95"],
            "median_edge_length": scales["median_edge_length"],
        },
        "shape_metrics": shape,
    }


def extract_fresh_organ_subgraph(
    masuta_data: dict,
    organ_name: str,
    rule: dict,
) -> tuple[dict, dict]:
    """Extract an organ-specific >=3-vertex subgraph from fresh masuta_from_csv.json."""
    includes = rule["include"]
    excludes = rule["exclude"]
    selected_ids = {
        node["id"]
        for node in masuta_data["nodes"]
        if any(kw in node["label"].lower() for kw in includes)
        and not any(ex in node["label"].lower() for ex in excludes)
    }

    poly_induced = []
    all_induced_count = 0
    for edge in masuta_data["hyperedges"]:
        projected = [nid for nid in edge["nodes"] if nid in selected_ids]
        if not projected:
            continue
        all_induced_count += 1
        if len(projected) >= 3:
            poly_induced.append({"label": edge["label"], "nodes": projected})

    used_ids = {nid for edge in poly_induced for nid in edge["nodes"]}
    ordered_nodes = [node for node in masuta_data["nodes"] if node["id"] in used_ids]
    remap = {node["id"]: new_id for new_id, node in enumerate(ordered_nodes)}
    sub_nodes = [
        {"id": remap[node["id"]], "label": node["label"], "x": float(node["x"]), "y": float(node["y"])}
        for node in ordered_nodes
    ]
    xy = np.asarray([[n["x"], n["y"]] for n in sub_nodes], dtype=float)
    span = max(float(np.ptp(xy[:, 0])), float(np.ptp(xy[:, 1])), 1e-9) if len(xy) >= 2 else 1.0
    center = 0.5 * (xy.min(axis=0) + xy.max(axis=0)) if len(xy) else np.zeros(2)
    xy_norm = (xy - center) / span

    sub_edges = []
    for eid, edge in enumerate(poly_induced):
        mapped = np.asarray([remap[nid] for nid in edge["nodes"]], dtype=int)
        ordered = safe_starrize(mapped, xy_norm, min_area=1e-12).tolist()
        sub_edges.append({"id": eid, "label": edge["label"], "nodes": ordered})

    sub_data = {"nodes": sub_nodes, "hyperedges": sub_edges}
    meta = {
        "organ": organ_name,
        "description": rule["description"],
        "matched_vertex_count": len(selected_ids),
        "all_nonempty_induced_edge_count": all_induced_count,
        "polygon_subgraph_vertex_count": len(sub_nodes),
        "polygon_subgraph_edge_count": len(sub_edges),
    }
    return sub_data, meta


def build_masuta_fresh(
    *,
    masuta_csv: Path = DEFAULT_CSV_PATH,
    output_dir: Path = DEFAULT_OUTPUT_DIR,
    seed: int = 0,
    layout_method: str = "auto",
    sfdp_path: str | None = None,
    target_span: float = 100.0,
) -> dict:
    """Build masuta_from_csv.json and organ subgraphs strictly from masuta.csv."""
    rows, encoding_info = load_masuta_csv(masuta_csv)
    cleaned_edges, meta_records, change_log = clean_masuta_records(rows)

    vertex_labels = list(dict.fromkeys(m for edge in cleaned_edges for m in edge["members"]))
    idx_of = {lbl: i for i, lbl in enumerate(vertex_labels)}
    members_raw = [[idx_of[m] for m in edge["members"]] for edge in cleaned_edges]

    xy_world, members_ordered, layout_meta = compute_fresh_2d_layout(
        len(vertex_labels),
        members_raw,
        seed=seed,
        layout_method=layout_method,
        sfdp_path=sfdp_path,
        target_span=target_span,
    )

    nodes_out = [
        {"id": i, "label": lbl, "x": float(xy_world[i, 0]), "y": float(xy_world[i, 1])}
        for i, lbl in enumerate(vertex_labels)
    ]
    hyperedges_out = [
        {"id": eid, "label": edge["label"], "nodes": [int(v) for v in mem.tolist()]}
        for eid, (edge, mem) in enumerate(zip(cleaned_edges, members_ordered, strict=True))
    ]
    masuta_data = {"nodes": nodes_out, "hyperedges": hyperedges_out}

    output_dir.mkdir(parents=True, exist_ok=True)
    masuta_path = output_dir / "masuta_from_csv.json"
    write_json_canonical(masuta_path, masuta_data)
    masuta_summary = _summarize_dataset(masuta_path, masuta_data)

    # Extract Urologic and Gynecologic organ subgraphs from the fresh masuta_from_csv.json
    organ_summaries: dict[str, dict] = {}
    organ_paths: dict[str, Path] = {}
    for organ_name, rule in ORGAN_SUBGRAPH_RULES.items():
        sub_data, sub_meta = extract_fresh_organ_subgraph(masuta_data, organ_name, rule)
        sub_path = output_dir / rule["filename"]
        write_json_canonical(sub_path, sub_data)
        organ_paths[organ_name] = sub_path
        organ_summaries[organ_name] = {
            **sub_meta,
            **_summarize_dataset(sub_path, sub_data),
        }

    cleaning_log_path = output_dir / "masuta_fresh_cleaning_log.json"
    meta_rows_path = output_dir / "masuta_fresh_meta_rows.json"
    cleaning_log_sha = write_json_canonical(
        cleaning_log_path,
        {
            "uses_original_json": False,
            "uses_original_txt": False,
            "source_file": masuta_csv.name,
            "source_encoding_audit": encoding_info,
            "layout_generation": layout_meta,
            "change_count": len(change_log),
            "changes": change_log,
        },
    )
    meta_rows_sha = write_json_canonical(
        meta_rows_path,
        {
            "source_file": masuta_csv.name,
            "source_sha256": encoding_info["raw_sha256"],
            "separated_row_count": len(meta_records),
            "records": meta_records,
        },
    )

    manifest = {
        "schema_version": 1,
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "policy": "fresh_from_masuta_csv_only_zero_original_json_dependency",
        "uses_original_json": False,
        "uses_original_txt": False,
        "source_csv": {
            "path": masuta_csv.name,
            "sha256": encoding_info["raw_sha256"],
            "row_count": encoding_info["raw_row_count"],
            "encoding_audit": encoding_info,
        },
        "layout_generation": layout_meta,
        "datasets": {
            "masuta_from_csv": masuta_summary,
            "organ_urologic_from_csv": organ_summaries["Urologic"],
            "organ_gynecologic_from_csv": organ_summaries["Gynecologic"],
        },
        "auxiliary_files": {
            cleaning_log_path.name: {"sha256": cleaning_log_sha},
            meta_rows_path.name: {"sha256": meta_rows_sha},
        },
    }
    manifest_path = output_dir / "masuta_fresh_manifest.json"
    manifest_sha = write_json_canonical(manifest_path, manifest)

    return {
        "manifest_path": manifest_path,
        "manifest_sha256": manifest_sha,
        "manifest": manifest,
        "masuta_path": masuta_path,
        "organ_paths": organ_paths,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv", type=Path, default=DEFAULT_CSV_PATH)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--layout-method", choices=("auto", "sfdp", "spectral"), default="auto")
    parser.add_argument("--sfdp", type=str, default=None)
    parser.add_argument("--target-span", type=float, default=100.0)
    args = parser.parse_args(argv)

    res = build_masuta_fresh(
        masuta_csv=args.csv,
        output_dir=args.output_dir,
        seed=args.seed,
        layout_method=args.layout_method,
        sfdp_path=args.sfdp,
        target_span=args.target_span,
    )
    print(f"Manifest written: {res['manifest_path']} (sha256={res['manifest_sha256'][:16]}...)")
    for key, info in res["manifest"]["datasets"].items():
        print(
            f"  {key:28s} V={info['vertex_count']:4d} E={info['hyperedge_count']:3d} "
            f"faces={info['polygon_count']:3d} K_dsatur={info['dsatur_K']:2d} "
            f"(lb={info['clique_lower_bound']:2d}) ov={info['overlaps_total']:4d} "
            f"0-sh={info['overlaps_0_shared']:4d} ({info['zero_shared_ratio']*100:5.1f}%) "
            f"d_min={info['shape_metrics']['minimum_node_distance']:.4f}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
