"""Run the existing LP baseline with an explicit one-thread HiGHS configuration."""

from functools import partial
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

import solve_layers_dsatur_l1 as solver


if __name__ == "__main__":
    solver.linprog = partial(solver.linprog, options={"threads": 1, "parallel": False})
    arguments = solver.parse_arguments()
    print("HiGHS settings: threads=1 parallel=False", flush=True)
    solver.solve_layer_assignment(
        arguments.input_file, arguments.output_file, arguments.reg, arguments.compare,
    )
