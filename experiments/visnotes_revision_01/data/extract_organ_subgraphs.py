#!/usr/bin/env python3
"""Extract three organ-specific subgraphs from cleaned_masuta.json.

Each subgraph is defined by an explicit, reproducible vertex classification
dictionary (include/exclude substring rules), projected onto polygon edges
(|V_e| >= 3), boundary-ordered via starrize when needed, and profiled for
polygon shape quality, overlap structure, and DSatur layer bounds.
"""

from __future__ import annotations

import argparse
from collections import Counter
from pathlib import Path
import sys

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from experiments.tree_optimization_comparison_01.review_results import make_geometry, read_json
from experiments.visnotes_metrics import overlap_bounds, overlap_profile
from experiments.visnotes_revision_01.data.io_utils import REG, write_json
from solve_polygon_layout import PolygonProblem, face_metrics, measure, starrize

DEFAULT_DATA_DIR = Path(__file__).resolve().parent

ORGAN_RULES = {
    "Hematolymphoid": {
        "filename": "organ_hematolymphoid.json",
        "description": "Lymphomas, leukemias, myeloid sarcoma, plasmacytoma, and benign lymphoid lesions.",
        "include": (
            "lymphoma",
            "leukemia",
            "leukaemia",
            "myeloid sarcoma",
            "plasmacytoma",
            "lymphoid",
        ),
        "exclude": ("carcinoma with lymphoid stroma",),
    },
    "Urologic": {
        "filename": "organ_urologic.json",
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
        "filename": "organ_gynecologic.json",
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


def classify_vertices(nodes: list[dict]) -> dict[str, set[str]]:
    classified: dict[str, set[str]] = {}
    for organ, rule in ORGAN_RULES.items():
        includes = rule["include"]
        excludes = rule["exclude"]
        matched = {
            node["label"]
            for node in nodes
            if any(kw in node["label"].lower() for kw in includes)
            and not any(ex in node["label"].lower() for ex in excludes)
        }
        classified[organ] = matched

    # Verify strict mutual disjointness across the three organ dictionaries.
    organs = list(classified)
    for i, a in enumerate(organs):
        for b in organs[i + 1:]:
            overlap = classified[a] & classified[b]
            if overlap:
                raise ValueError(f"Organ classification overlap between {a} and {b}: {sorted(overlap)}")
    return classified


def extract_organ_subgraphs(
    cleaned_path: Path = DEFAULT_DATA_DIR / "cleaned_masuta.json",
    output_dir: Path = DEFAULT_DATA_DIR,
) -> dict:
    source = read_json(cleaned_path)
    classified = classify_vertices(source["nodes"])

    summaries = {}
    output_paths = {}

    for organ, rule in ORGAN_RULES.items():
        selected_labels = classified[organ]
        selected_source_ids = {
            node["id"] for node in source["nodes"] if node["label"] in selected_labels
        }

        all_induced = []
        poly_induced = []
        for edge in source["hyperedges"]:
            projected = [nid for nid in edge["nodes"] if nid in selected_source_ids]
            if not projected:
                continue
            all_induced.append({"label": edge["label"], "nodes": projected})
            if len(projected) >= 3:
                poly_induced.append({"label": edge["label"], "nodes": projected})

        used_source_ids = {nid for edge in poly_induced for nid in edge["nodes"]}
        # Preserve canonical source vertex ordering.
        ordered_source_nodes = [
            node for node in source["nodes"] if node["id"] in used_source_ids
        ]
        remap = {node["id"]: new_id for new_id, node in enumerate(ordered_source_nodes)}
        sub_nodes = [
            {"id": remap[node["id"]], "label": node["label"], "x": node["x"], "y": node["y"]}
            for node in ordered_source_nodes
        ]
        xy = np.array([[n["x"], n["y"]] for n in sub_nodes], dtype=float)

        sub_edges = []
        for eid, edge in enumerate(poly_induced):
            mapped = [remap[nid] for nid in edge["nodes"]]
            ordered = starrize(mapped, xy).tolist()
            sub_edges.append({"id": eid, "label": edge["label"], "nodes": ordered})

        sub_data = {"nodes": sub_nodes, "hyperedges": sub_edges}
        out_path = output_dir / rule["filename"]
        write_json(out_path, sub_data)
        output_paths[organ] = out_path

        problem = PolygonProblem(sub_data)
        shape = measure(problem, problem.initial, reorder=False)
        faces = face_metrics(problem, problem.initial, reorder=False)
        geometry = make_geometry(out_path, REG)
        bounds = overlap_bounds(geometry.size, geometry.overlaps)
        profile = overlap_profile(geometry)
        all_arities = Counter(len(edge["nodes"]) for edge in all_induced)

        summaries[organ] = {
            "file": out_path.name,
            "sha256": geometry.hashes["input_sha256"],
            "problem_signature": geometry.hashes["problem_signature"],
            "rule": {
                "description": rule["description"],
                "include": list(rule["include"]),
                "exclude": list(rule["exclude"]),
            },
            "matched_vertex_count": len(selected_labels),
            "all_nonempty_induced_edge_count": len(all_induced),
            "all_nonempty_induced_arity_counts": {str(k): v for k, v in sorted(all_arities.items())},
            "polygon_subgraph_vertex_count": len(sub_nodes),
            "polygon_subgraph_edge_count": len(sub_edges),
            "shape_metrics": shape,
            "face_area_min": min(f["area"] for f in faces) if faces else 0.0,
            "face_area_max": max(f["area"] for f in faces) if faces else 0.0,
            "face_regularity_max": max(f["regularity_ratio"] for f in faces) if faces else 1.0,
            "overlap_bounds": bounds,
            "overlap_profile": profile,
            "vertices": [node["label"] for node in sub_nodes],
        }

    summary_payload = {
        "source_file": cleaned_path.name,
        "regularization": REG,
        "organs": summaries,
    }
    summary_path = output_dir / "organ_subgraphs_summary.json"
    write_json(summary_path, summary_payload)
    return {
        "summary_path": summary_path,
        "output_paths": output_paths,
        "summary": summary_payload,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cleaned", type=Path, default=DEFAULT_DATA_DIR / "cleaned_masuta.json")
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_DATA_DIR)
    args = parser.parse_args(argv)
    result = extract_organ_subgraphs(cleaned_path=args.cleaned, output_dir=args.output_dir)
    for organ, info in result["summary"]["organs"].items():
        ob = info["overlap_bounds"]
        sm = info["shape_metrics"]
        print(
            f"{organ}: V={info['polygon_subgraph_vertex_count']}, E={info['polygon_subgraph_edge_count']}, "
            f"invalid={sm['invalid_faces']}, overlaps={ob['overlap_count']}, "
            f"clique_lb={ob['clique_lower_bound']}, dsatur={ob['dsatur_upper_bound']}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
