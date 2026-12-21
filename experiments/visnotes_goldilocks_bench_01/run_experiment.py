#!/usr/bin/env python3
"""Skill-compliant entrypoint (.agents/skills/run-experiment/SKILL.md L18)
for visnotes_goldilocks_bench_01 (Phase 3A Definitive 8-Dataset Multi-Seed Benchmark).

Delegates directly to experiments/visnotes_goldilocks_bench_01/run_benchmark.py
with single-threaded BLAS enforced before any numerical library import.
"""

from __future__ import annotations

import os
from pathlib import Path
import sys

os.environ.update(
    {
        "OMP_NUM_THREADS": "1",
        "OPENBLAS_NUM_THREADS": "1",
        "MKL_NUM_THREADS": "1",
        "BLIS_NUM_THREADS": "1",
        "NUMEXPR_NUM_THREADS": "1",
    }
)

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from experiments.visnotes_goldilocks_bench_01.run_benchmark import main


if __name__ == "__main__":
    raise SystemExit(main())
