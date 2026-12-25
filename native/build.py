#!/usr/bin/env python3
"""Build native C++ shared libraries (compact_search, xy_repair_kernel, coopt_25d_kernel)."""

from __future__ import annotations

import argparse
from pathlib import Path
import shutil
import subprocess
import sys

TARGET_SOURCES: dict[str, str] = {
    "compact_search": "compact_search.cpp",
    "xy_repair_kernel": "xy_repair_kernel.cpp",
    "coopt_25d_kernel": "coopt_25d_kernel.cpp",
}


def library_filename(target: str) -> str:
    if target not in TARGET_SOURCES:
        raise ValueError(f"Unknown native build target: {target!r}")
    if sys.platform == "win32":
        return f"{target}.dll"
    if sys.platform == "darwin":
        return f"lib{target}.dylib"
    return f"lib{target}.so"


def default_output_path(native_dir: Path, target: str = "compact_search") -> Path:
    return native_dir / "build" / library_filename(target)


def build_command(source: Path, output: Path, compiler: str | None = None) -> list[str]:
    if compiler is None:
        compiler = shutil.which("c++" if sys.platform == "darwin" else "g++")
        if compiler is None:
            raise FileNotFoundError("C++ compiler (g++ / c++) not found on PATH.")
    cmd = [compiler, "-O3", "-DNDEBUG", "-fno-math-errno", "-ffp-contract=off", "-std=c++17"]
    if sys.platform == "win32":
        cmd.extend(["-shared", "-static-libstdc++", "-static-libgcc"])
    elif sys.platform == "darwin":
        cmd.append("-dynamiclib")
    else:
        cmd.extend(["-fPIC", "-shared"])
    cmd.extend([str(source), "-o", str(output)])
    return cmd


def build_target(
    target: str,
    native_dir: Path | None = None,
    *,
    compiler: str | None = None,
    output: Path | None = None,
) -> Path:
    if target not in TARGET_SOURCES:
        raise ValueError(f"Unknown native build target: {target!r}")
    base_dir = native_dir or Path(__file__).resolve().parent
    source = base_dir / TARGET_SOURCES[target]
    if not source.is_file():
        raise FileNotFoundError(f"Native source not found: {source}")
    out_path = output.resolve() if output is not None else default_output_path(base_dir, target)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    cmd = build_command(source, out_path, compiler=compiler)
    print(" ".join(cmd))
    subprocess.run(cmd, check=True)
    return out_path


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--target",
        choices=(*TARGET_SOURCES.keys(), "all"),
        default=None,
        help="Target shared library to build (default: all, or compact_search when --output is set).",
    )
    parser.add_argument("--compiler", help="Optional compiler executable path.")
    parser.add_argument("--output", type=Path, help="Optional output shared library path (single target only).")
    args = parser.parse_args(argv)

    native_dir = Path(__file__).resolve().parent
    if args.output is not None:
        target = "compact_search" if args.target in (None, "all") else args.target
        if args.target == "all":
            raise ValueError("--output cannot be used with --target all")
        build_target(target, native_dir, compiler=args.compiler, output=args.output)
        return 0

    targets = list(TARGET_SOURCES.keys()) if args.target in (None, "all") else [args.target]
    for target in targets:
        build_target(target, native_dir, compiler=args.compiler)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
