#!/usr/bin/env python3
"""Build the native C++ compact_search shared library."""

from __future__ import annotations

import argparse
from pathlib import Path
import shutil
import subprocess
import sys


def default_output_path(native_dir: Path) -> Path:
    name = {
        "win32": "compact_search.dll",
        "darwin": "libcompact_search.dylib",
    }.get(sys.platform, "libcompact_search.so")
    return native_dir / "build" / name


def build_command(source: Path, output: Path, compiler: str | None = None) -> list[str]:
    if compiler is None:
        compiler = shutil.which("c++" if sys.platform == "darwin" else "g++")
        if compiler is None:
            raise FileNotFoundError("C++ compiler (g++ / c++) not found on PATH.")
    cmd = [compiler, "-O3", "-DNDEBUG", "-std=c++17"]
    if sys.platform == "win32":
        cmd.extend(["-shared", "-static-libstdc++", "-static-libgcc"])
    elif sys.platform == "darwin":
        cmd.append("-dynamiclib")
    else:
        cmd.extend(["-fPIC", "-shared"])
    cmd.extend([str(source), "-o", str(output)])
    return cmd


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compiler", help="Optional compiler executable path.")
    parser.add_argument("--output", type=Path, help="Optional output shared library path.")
    args = parser.parse_args(argv)

    native_dir = Path(__file__).resolve().parent
    source = native_dir / "compact_search.cpp"
    output = args.output.resolve() if args.output else default_output_path(native_dir)
    output.parent.mkdir(parents=True, exist_ok=True)
    cmd = build_command(source, output, compiler=args.compiler)
    print(" ".join(cmd))
    subprocess.run(cmd, check=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
