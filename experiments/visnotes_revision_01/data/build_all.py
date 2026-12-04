#!/usr/bin/env python3
"""Build all VisNotes revision 01 datasets and emit a verified SHA-256 manifest."""

from __future__ import annotations

import argparse
from pathlib import Path
import sys

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from experiments.tree_optimization_comparison_01.review_results import file_hash
from experiments.visnotes_revision_01.data.clean_masuta import build_cleaned_masuta, build_separated_masuta
from experiments.visnotes_revision_01.data.extract_organ_subgraphs import extract_organ_subgraphs
from experiments.visnotes_revision_01.data.io_utils import REG, summarize_dataset, write_json
from experiments.visnotes_revision_01.data.prepare_hgpolyvis_benchmarks import build_hgpolyvis_benchmarks
from experiments.visnotes_revision_01.data.prepare_public_benchmarks import build_public_benchmarks

DEFAULT_DATA_DIR = Path(__file__).resolve().parent

DATASET_FILENAMES = (
    "cleaned_masuta.json",
    "cleaned_masuta_separated.json",
    "organ_hematolymphoid.json",
    "organ_urologic.json",
    "organ_gynecologic.json",
    "dblp_tvcg.json",
    "dblp_tpami.json",
    "marseille_fixed.json",
    "dblp_tor_2020.json",
    "dblp_thms_2023.json",
    "dblp_tpami_2020.json",
)

AUXILIARY_FILENAMES = (
    "masuta_cleaning_log.json",
    "masuta_collision_separation_log.json",
    "masuta_meta_rows.json",
    "organ_subgraphs_summary.json",
    "public_benchmarks_summary.json",
    "hgpolyvis_benchmarks_summary.json",
)


def build_all(output_dir: Path = DEFAULT_DATA_DIR) -> dict:
    build_cleaned_masuta(output_dir=output_dir)
    build_separated_masuta(cleaned_path=output_dir / "cleaned_masuta.json", output_dir=output_dir)
    extract_organ_subgraphs(cleaned_path=output_dir / "cleaned_masuta.json", output_dir=output_dir)
    build_public_benchmarks(output_dir=output_dir)
    build_hgpolyvis_benchmarks(output_dir=output_dir)

    dataset_entries = {
        filename: summarize_dataset(output_dir / filename, reg=REG)
        for filename in DATASET_FILENAMES
    }

    auxiliary_entries = {
        filename: {
            "path": (
                (output_dir / filename).relative_to(REPO_ROOT).as_posix()
                if (output_dir / filename).is_relative_to(REPO_ROOT)
                else filename
            ),
            "sha256": file_hash(output_dir / filename),
        }
        for filename in AUXILIARY_FILENAMES
    }

    manifest = {
        "schema_version": 1,
        "regularization": REG,
        "source_inputs_sha256": {
            "masuta.csv": file_hash(REPO_ROOT / "masuta.csv"),
            "original.txt": file_hash(REPO_ROOT / "original.txt"),
            "original.json": file_hash(REPO_ROOT / "original.json"),
            "measure-01/provenance-public.json": file_hash(
                REPO_ROOT / "results" / "experiments" / "visnotes_agenda_a_01" / "measure-01" / "provenance-public.json"
            ),
        },
        "datasets": dataset_entries,
        "artifacts": auxiliary_entries,
    }

    write_json(output_dir / "manifest.json", manifest)
    return manifest


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_DATA_DIR)
    args = parser.parse_args(argv)
    manifest = build_all(output_dir=args.output_dir)
    for name, info in manifest["datasets"].items():
        ob = info["overlap_bounds"]
        print(
            f"{name:28s} V={info['vertex_count']:4d} E={info['hyperedge_count']:3d} "
            f"invalid={info['shape_metrics']['invalid_faces']} overlaps={ob['overlap_count']:4d} "
            f"chi=[{ob['clique_lower_bound']}, {ob['dsatur_upper_bound']}]"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
