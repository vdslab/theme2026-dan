"""ctypes wrapper, DLL auto-build/load, and Python fallback for native coopt_25d_kernel."""

from __future__ import annotations

from collections import Counter
from ctypes import CDLL, POINTER, Structure, byref, c_double, c_int32
from pathlib import Path
import subprocess
import sys
import time
from typing import Any

import numpy as np

from native.build import build_target, default_output_path

NATIVE_DIR = Path(__file__).resolve().parent
REPO_ROOT = NATIVE_DIR.parent

COOPT_ABI_VERSION = 2

COOPT_SCALE_LEGACY = 0
COOPT_SCALE_FAIR = 1

COOPT_FLAG_STARRIZE = 1 << 0
COOPT_FLAG_STRICT_STARRIZE_IMPROVE = 1 << 1
COOPT_FLAG_2OPT_BOUNDARY = 1 << 2
COOPT_FLAG_FINAL_REPAIR = 1 << 3
COOPT_FLAG_ENFORCE_MAX_DISP = 1 << 4
COOPT_FLAG_INITIAL_REPAIR = 1 << 5
COOPT_FLAG_MONOTONE_GUARD = 1 << 6

COOPT_OPT_LBFGS = 0
COOPT_OPT_BB_JACOBI = 1
COOPT_OPT_ADAM = 2

_OPT_MODE_MAP = {
    "lbfgs": COOPT_OPT_LBFGS,
    "bb": COOPT_OPT_BB_JACOBI,
    "bb_jacobi": COOPT_OPT_BB_JACOBI,
    "adam": COOPT_OPT_ADAM,
}

Int32Pointer = POINTER(c_int32)
DoublePointer = POINTER(c_double)


class CooptParamsC(Structure):
    _fields_ = [
        ("mu", c_double),
        ("free_init", c_int32),
        ("inner_steps", c_int32),
        ("refresh_interval", c_int32),
        ("w_pr", c_double),
        ("w_pa", c_double),
        ("w_conv", c_double),
        ("w_area_floor", c_double),
        ("w_sep", c_double),
        ("w_fi", c_double),
        ("fi_pillar_boost", c_double),
        ("w_coh", c_double),
        ("w_proj", c_double),
        ("w_scale", c_double),
        ("w_edge2", c_double),
        ("sep_margin_frac", c_double),
        ("pen_margin_frac", c_double),
        ("proj_margin_frac", c_double),
        ("lse_tau_frac", c_double),
        ("step_scale", c_double),
        ("max_step_frac", c_double),
        ("max_disp_frac", c_double),
        ("med_edge_ref", c_double),
        ("rms_ref", c_double),
        ("d_min_norm", c_double),
        ("cycle_decay", c_double),
        ("time_budget", c_double),
        ("optimizer_mode", c_int32),
        ("flags", c_int32),
        ("w_area_log", c_double),
        ("w_area_barrier", c_double),
        ("area_barrier_frac", c_double),
        ("fill_target_lo", c_double),
        ("fill_target_hi", c_double),
        ("scale_fair_mode", c_int32),
        ("_pad_v3", c_int32),
    ]


class CooptEvalInputC(Structure):
    _fields_ = [
        ("n_nodes", c_int32),
        ("m_faces", c_int32),
        ("m_edges2", c_int32),
        ("x", DoublePointer),
        ("y", DoublePointer),
        ("x0", DoublePointer),
        ("y0", DoublePointer),
        ("face_offsets", Int32Pointer),
        ("face_nodes", Int32Pointer),
        ("face_layers", Int32Pointer),
        ("min_face_areas", DoublePointer),
        ("e2_u", Int32Pointer),
        ("e2_v", Int32Pointer),
        ("e2_target", DoublePointer),
        ("node_z_lo", Int32Pointer),
        ("node_z_hi", Int32Pointer),
        ("params", CooptParamsC),
        ("compute_grad", c_int32),
        ("area_target_per_face", DoublePointer),
    ]


class CooptEvalOutputC(Structure):
    _fields_ = [
        ("total_energy", c_double),
        ("e_shape", c_double),
        ("e_sep", c_double),
        ("e_fi", c_double),
        ("e_coh", c_double),
        ("e_proj", c_double),
        ("e_scale", c_double),
        ("e_edge2", c_double),
        ("e_anchor", c_double),
        ("grad_x", DoublePointer),
        ("grad_y", DoublePointer),
        ("invalid_faces", c_int32),
        ("degenerate_faces", c_int32),
        ("active_sep_pairs", c_int32),
        ("active_pen_pairs", c_int32),
        ("active_proj_pairs", c_int32),
        ("e_area_log", c_double),
        ("e_area_barrier", c_double),
    ]


class CooptXYInputC(Structure):
    _fields_ = [
        ("n_nodes", c_int32),
        ("m_faces", c_int32),
        ("m_edges2", c_int32),
        ("x_init", DoublePointer),
        ("y_init", DoublePointer),
        ("x0", DoublePointer),
        ("y0", DoublePointer),
        ("face_offsets", Int32Pointer),
        ("face_nodes", Int32Pointer),
        ("face_layers", Int32Pointer),
        ("min_face_areas", DoublePointer),
        ("e2_u", Int32Pointer),
        ("e2_v", Int32Pointer),
        ("e2_target", DoublePointer),
        ("node_z_lo", Int32Pointer),
        ("node_z_hi", Int32Pointer),
        ("params", CooptParamsC),
        ("area_target_per_face", DoublePointer),
    ]


class CooptXYOutputC(Structure):
    _fields_ = [
        ("out_x", DoublePointer),
        ("out_y", DoublePointer),
        ("out_face_nodes", Int32Pointer),
        ("energy_before", c_double),
        ("energy_after", c_double),
        ("steps_completed", c_int32),
        ("line_search_accepted", c_int32),
        ("line_search_backtracks", c_int32),
        ("starrize_applied", c_int32),
        ("two_opt_swaps", c_int32),
        ("invalid_faces_after", c_int32),
        ("degenerate_faces_after", c_int32),
        ("active_sep_pairs", c_int32),
        ("active_pen_pairs", c_int32),
        ("active_proj_pairs", c_int32),
        ("invalid_faces_before", c_int32),
        ("reverted_to_initial", c_int32),
        ("elapsed_seconds", c_double),
    ]


_LIBRARY_CACHE: dict[Path, CDLL] = {}
_RESOLVED_DEFAULT_PATH: Path | None = None
_DEFAULT_LOADED_LIB: CDLL | None = None


def default_library_path() -> Path:
    return default_output_path(NATIVE_DIR, target="coopt_25d_kernel")


def _source_mtime() -> float:
    mtimes = []
    for name in ("coopt_25d_kernel.cpp", "coopt_25d_kernel.h"):
        p = NATIVE_DIR / name
        if p.is_file():
            mtimes.append(p.stat().st_mtime)
    return max(mtimes) if mtimes else 0.0


def resolve_coopt_library() -> Path | None:
    """Locate `coopt_25d_kernel` DLL/.so in current worktree or git common repo (cached)."""
    global _RESOLVED_DEFAULT_PATH
    if _RESOLVED_DEFAULT_PATH is not None and _RESOLVED_DEFAULT_PATH.is_file():
        return _RESOLVED_DEFAULT_PATH

    local = default_library_path()
    if local.is_file():
        _RESOLVED_DEFAULT_PATH = local
        return local

    try:
        out = subprocess.check_output(
            ["git", "rev-parse", "--git-common-dir"],
            cwd=str(REPO_ROOT),
            stderr=subprocess.DEVNULL,
            text=True,
            timeout=3,
        ).strip()
        if out:
            common_git = Path(out)
            if not common_git.is_absolute():
                common_git = (REPO_ROOT / common_git).resolve()
            common_native = common_git.parent / "native"
            cand = default_output_path(common_native, target="coopt_25d_kernel")
            if cand.is_file():
                _RESOLVED_DEFAULT_PATH = cand
                return cand
    except Exception:
        pass
    return None


def build_coopt_library(*, force: bool = False, compiler: str | None = None, output: Path | None = None) -> Path:
    """Build `coopt_25d_kernel` shared library if missing, stale, or forced."""
    global _RESOLVED_DEFAULT_PATH, _DEFAULT_LOADED_LIB
    out_path = output.resolve() if output is not None else default_library_path()
    if not force and out_path.is_file():
        if out_path.stat().st_mtime >= _source_mtime():
            return out_path
    built = build_target("coopt_25d_kernel", NATIVE_DIR, compiler=compiler, output=out_path)
    _LIBRARY_CACHE.pop(built.resolve(), None)
    if output is None or built.resolve() == default_library_path().resolve():
        _RESOLVED_DEFAULT_PATH = built.resolve()
        _DEFAULT_LOADED_LIB = None
    return built


def _bind_library(path: Path) -> CDLL:
    resolved = path.resolve(strict=True)
    cached = _LIBRARY_CACHE.get(resolved)
    if cached is not None:
        return cached

    lib = CDLL(str(resolved))
    try:
        abi_fn = lib.coopt_25d_abi_version
        eval_fn = lib.coopt_25d_eval_xy
        opt_fn = lib.coopt_25d_optimize_xy
    except AttributeError as exc:
        raise RuntimeError(f"Missing coopt_25d entry point in {resolved}.") from exc

    abi_fn.argtypes = ()
    abi_fn.restype = c_int32
    ver = int(abi_fn())
    if ver != COOPT_ABI_VERSION:
        raise RuntimeError(
            f"Unsupported coopt_25d ABI version {ver} in {resolved} (expected {COOPT_ABI_VERSION})."
        )

    eval_fn.argtypes = (POINTER(CooptEvalInputC), POINTER(CooptEvalOutputC))
    eval_fn.restype = c_int32
    opt_fn.argtypes = (POINTER(CooptXYInputC), POINTER(CooptXYOutputC))
    opt_fn.restype = c_int32

    # Optional Phase-2 fast geometry & graph kernels
    if hasattr(lib, "coopt_25d_extract_overlaps"):
        fn = lib.coopt_25d_extract_overlaps
        fn.argtypes = (
            c_int32, c_int32, DoublePointer, DoublePointer,
            Int32Pointer, Int32Pointer, Int32Pointer, c_double,
            c_int32, Int32Pointer, Int32Pointer, Int32Pointer,
            c_int32, Int32Pointer, Int32Pointer, Int32Pointer,
        )
        fn.restype = c_int32
    if hasattr(lib, "coopt_25d_build_projection_tables"):
        fn = lib.coopt_25d_build_projection_tables
        fn.argtypes = (
            c_int32, c_int32, DoublePointer, DoublePointer,
            Int32Pointer, Int32Pointer, Int32Pointer,
            c_int32, c_int32, c_double,
            c_int32, Int32Pointer, Int32Pointer, Int32Pointer, Int32Pointer,
            c_int32, Int32Pointer, Int32Pointer, Int32Pointer, Int32Pointer, Int32Pointer,
        )
        fn.restype = c_int32
    if hasattr(lib, "coopt_25d_build_proj_csr"):
        fn = lib.coopt_25d_build_proj_csr
        fn.argtypes = (
            c_int32, c_int32, Int32Pointer, Int32Pointer,
            Int32Pointer, Int32Pointer, Int32Pointer, Int32Pointer,
        )
        fn.restype = c_int32
    if hasattr(lib, "coopt_25d_point_in_faces"):
        fn = lib.coopt_25d_point_in_faces
        fn.argtypes = (
            c_int32, c_int32, DoublePointer, DoublePointer,
            Int32Pointer, Int32Pointer, c_double, DoublePointer,
            c_int32, Int32Pointer, Int32Pointer, Int32Pointer, Int32Pointer,
            c_int32, Int32Pointer, Int32Pointer, Int32Pointer,
        )
        fn.restype = c_int32
    if hasattr(lib, "coopt_25d_dsatur_coloring"):
        fn = lib.coopt_25d_dsatur_coloring
        fn.argtypes = (c_int32, c_int32, Int32Pointer, Int32Pointer, Int32Pointer)
        fn.restype = c_int32

    _LIBRARY_CACHE[resolved] = lib
    return lib


def load_coopt_library(
    library_path: Path | None = None,
    *,
    auto_build: bool = False,
    force_rebuild: bool = False,
) -> CDLL | None:
    """Load `coopt_25d_kernel` DLL/.so with optional automatic build."""
    global _DEFAULT_LOADED_LIB
    if library_path is None and not force_rebuild and not auto_build and _DEFAULT_LOADED_LIB is not None:
        return _DEFAULT_LOADED_LIB

    if force_rebuild:
        target_path = build_coopt_library(force=True, output=library_path)
        lib = _bind_library(target_path)
        if library_path is None:
            _DEFAULT_LOADED_LIB = lib
        return lib

    if library_path is not None:
        p = Path(library_path)
        if not p.is_file():
            if auto_build:
                p = build_coopt_library(force=False, output=p)
            else:
                return None
        elif auto_build and p.stat().st_mtime < _source_mtime():
            p = build_coopt_library(force=True, output=p)
        try:
            return _bind_library(p)
        except RuntimeError:
            if not auto_build:
                raise
            p = build_coopt_library(force=True, output=p)
            return _bind_library(p)

    local_default = default_library_path()
    if auto_build:
        try:
            built = build_coopt_library(force=False, output=local_default)
            try:
                lib = _bind_library(built)
            except RuntimeError:
                built = build_coopt_library(force=True, output=local_default)
                lib = _bind_library(built)
            _DEFAULT_LOADED_LIB = lib
            return lib
        except Exception:
            pass

    found = resolve_coopt_library()
    if found is None:
        return None
    try:
        lib = _bind_library(found)
        _DEFAULT_LOADED_LIB = lib
        return lib
    except Exception:
        return None


def is_native_available(*, auto_build: bool = False) -> bool:
    return load_coopt_library(auto_build=auto_build) is not None


def _ptr_double(arr: np.ndarray) -> DoublePointer:
    if len(arr) == 0:
        return DoublePointer()
    return arr.ctypes.data_as(DoublePointer)


def _ptr_int32(arr: np.ndarray) -> Int32Pointer:
    if len(arr) == 0:
        return Int32Pointer()
    return arr.ctypes.data_as(Int32Pointer)


def _pack_topology(
    n_nodes: int,
    members: list[np.ndarray],
    face_indices: list[int],
    edge2_indices: list[int],
    min_face_areas: np.ndarray,
    edge2_target_len: np.ndarray,
    layers: np.ndarray,
    node_z_span: list[tuple[int, int] | None],
) -> dict[str, np.ndarray]:
    m_faces = len(face_indices)
    offsets = np.zeros(m_faces + 1, dtype=np.int32)
    if m_faces > 0:
        lengths = [len(members[fi]) for fi in face_indices]
        np.cumsum(lengths, out=offsets[1:])
        face_nodes = np.concatenate([np.asarray(members[fi], dtype=np.int32) for fi in face_indices]).astype(
            np.int32, copy=False
        )
        face_layers = np.asarray([int(layers[fi]) for fi in face_indices], dtype=np.int32)
        min_areas = np.ascontiguousarray(min_face_areas, dtype=np.float64)
    else:
        face_nodes = np.zeros(0, dtype=np.int32)
        face_layers = np.zeros(0, dtype=np.int32)
        min_areas = np.zeros(0, dtype=np.float64)

    if edge2_indices:
        e2_u = np.asarray([int(members[ei][0]) for ei in edge2_indices], dtype=np.int32)
        e2_v = np.asarray([int(members[ei][1]) for ei in edge2_indices], dtype=np.int32)
        e2_tgt = np.ascontiguousarray(edge2_target_len, dtype=np.float64)
    else:
        e2_u = np.zeros(0, dtype=np.int32)
        e2_v = np.zeros(0, dtype=np.int32)
        e2_tgt = np.zeros(0, dtype=np.float64)

    node_z_lo = np.ones(n_nodes, dtype=np.int32)
    node_z_hi = np.zeros(n_nodes, dtype=np.int32)
    for i, sp in enumerate(node_z_span):
        if sp is not None:
            node_z_lo[i] = int(sp[0])
            node_z_hi[i] = int(sp[1])

    return {
        "face_offsets": np.ascontiguousarray(offsets, dtype=np.int32),
        "face_nodes": np.ascontiguousarray(face_nodes, dtype=np.int32),
        "face_layers": np.ascontiguousarray(face_layers, dtype=np.int32),
        "min_face_areas": min_areas,
        "e2_u": np.ascontiguousarray(e2_u, dtype=np.int32),
        "e2_v": np.ascontiguousarray(e2_v, dtype=np.int32),
        "e2_target": e2_tgt,
        "node_z_lo": node_z_lo,
        "node_z_hi": node_z_hi,
    }


def compute_sublinear_area_targets(
    members: list[np.ndarray],
    face_indices: list[int],
    *,
    base_area: float,
    beta: float = 0.30,
    ref_degree: float = 3.0,
) -> np.ndarray:
    """Compute sublinear degree-scaled target face areas A_e* = base_area * (k_e / ref_degree)^(2*beta)."""
    if base_area <= 0.0:
        raise ValueError(f"base_area must be positive, got {base_area!r}")
    if ref_degree <= 0.0:
        raise ValueError(f"ref_degree must be positive, got {ref_degree!r}")
    if not face_indices:
        return np.zeros(0, dtype=np.float64)
    ks = np.asarray([max(3, len(members[fi])) for fi in face_indices], dtype=np.float64)
    return np.ascontiguousarray(float(base_area) * np.power(ks / float(ref_degree), 2.0 * float(beta)), dtype=np.float64)


def _prepare_area_targets(
    area_target_per_face: np.ndarray | None,
    m_faces: int,
) -> tuple[np.ndarray | None, DoublePointer]:
    if area_target_per_face is None:
        return None, DoublePointer()
    arr = np.ascontiguousarray(area_target_per_face, dtype=np.float64)
    if arr.ndim != 1 or len(arr) != m_faces:
        raise ValueError(f"area_target_per_face must have shape ({m_faces},), got {arr.shape}")
    return arr, _ptr_double(arr)


def _build_params_c(
    cfg: Any,
    *,
    med_edge_ref: float,
    rms_ref: float,
    d_min_norm: float,
    cycle_decay: float,
    optimizer_mode: str,
    enable_2opt: bool,
    final_repair: bool,
    w_area_floor: float | None,
    time_budget: float,
    w_area_log: float | None = None,
    w_area_barrier: float | None = None,
    area_barrier_frac: float | None = None,
    fill_target_lo: float | None = None,
    fill_target_hi: float | None = None,
    scale_fair_mode: int | None = None,
) -> CooptParamsC:
    mode_id = _OPT_MODE_MAP.get(optimizer_mode.lower(), COOPT_OPT_LBFGS)
    flags = 0
    if getattr(cfg, "allow_starrize", True):
        flags |= COOPT_FLAG_STARRIZE
    if getattr(cfg, "strict_starrize_improve", True):
        flags |= COOPT_FLAG_STRICT_STARRIZE_IMPROVE
    if enable_2opt:
        flags |= COOPT_FLAG_2OPT_BOUNDARY
    if final_repair:
        flags |= COOPT_FLAG_FINAL_REPAIR
    flags |= COOPT_FLAG_INITIAL_REPAIR | COOPT_FLAG_MONOTONE_GUARD
    max_disp = getattr(cfg, "max_disp_frac", None)
    free_init = bool(getattr(cfg, "free_init", False))
    if max_disp is not None and not free_init:
        flags |= COOPT_FLAG_ENFORCE_MAX_DISP

    w_scale = float(getattr(cfg, "w_scale", 10.0))
    area_floor_w = (0.45 * w_scale) if w_area_floor is None else float(w_area_floor)

    v_w_area_log = float(getattr(cfg, "w_area_log", 0.0)) if w_area_log is None else float(w_area_log)
    v_w_area_barrier = float(getattr(cfg, "w_area_barrier", 0.0)) if w_area_barrier is None else float(w_area_barrier)
    v_area_barrier_frac = (
        float(getattr(cfg, "area_barrier_frac", 0.25)) if area_barrier_frac is None else float(area_barrier_frac)
    )
    v_fill_lo = float(getattr(cfg, "fill_target_lo", 0.0)) if fill_target_lo is None else float(fill_target_lo)
    v_fill_hi = float(getattr(cfg, "fill_target_hi", 0.0)) if fill_target_hi is None else float(fill_target_hi)
    v_scale_fair = int(getattr(cfg, "scale_fair_mode", COOPT_SCALE_LEGACY)) if scale_fair_mode is None else int(scale_fair_mode)

    return CooptParamsC(
        mu=float(getattr(cfg, "mu", 0.0)),
        free_init=1 if free_init else 0,
        inner_steps=int(getattr(cfg, "inner_steps", 75)),
        refresh_interval=int(getattr(cfg, "refresh_interval", 6)),
        w_pr=float(getattr(cfg, "w_pr", 1.6)),
        w_pa=float(getattr(cfg, "w_pa", 0.8)),
        w_conv=float(getattr(cfg, "w_conv", 3.0)),
        w_area_floor=area_floor_w,
        w_sep=float(getattr(cfg, "w_sep", 14.0)),
        w_fi=float(getattr(cfg, "w_fi", 12.0)),
        fi_pillar_boost=float(getattr(cfg, "fi_pillar_boost", 2.5)),
        w_coh=float(getattr(cfg, "w_coh", 0.35)),
        w_proj=float(getattr(cfg, "w_proj", 4.5)),
        w_scale=w_scale,
        w_edge2=float(getattr(cfg, "w_edge2", 0.30)),
        sep_margin_frac=float(getattr(cfg, "sep_margin_frac", 0.08)),
        pen_margin_frac=float(getattr(cfg, "pen_margin_frac", 0.06)),
        proj_margin_frac=float(getattr(cfg, "proj_margin_frac", 0.03)),
        lse_tau_frac=float(getattr(cfg, "lse_tau_frac", 0.14)),
        step_scale=float(getattr(cfg, "step_scale", 0.28)),
        max_step_frac=float(getattr(cfg, "max_step_frac", 0.035)),
        max_disp_frac=-1.0 if max_disp is None else float(max_disp),
        med_edge_ref=float(med_edge_ref),
        rms_ref=float(rms_ref),
        d_min_norm=float(d_min_norm),
        cycle_decay=float(cycle_decay),
        time_budget=float(time_budget),
        optimizer_mode=mode_id,
        flags=flags,
        w_area_log=v_w_area_log,
        w_area_barrier=v_w_area_barrier,
        area_barrier_frac=v_area_barrier_frac,
        fill_target_lo=v_fill_lo,
        fill_target_hi=v_fill_hi,
        scale_fair_mode=v_scale_fair,
        _pad_v3=0,
    )


def eval_xy_native(
    pos: np.ndarray,
    xy0: np.ndarray,
    members: list[np.ndarray],
    face_indices: list[int],
    edge2_indices: list[int],
    min_face_areas: np.ndarray,
    edge2_target_len: np.ndarray,
    layers: np.ndarray,
    node_z_span: list[tuple[int, int] | None],
    cfg: Any,
    *,
    med_edge_ref: float,
    rms_ref: float,
    d_min_norm: float,
    w_area_floor: float | None = None,
    area_target_per_face: np.ndarray | None = None,
    w_area_log: float | None = None,
    w_area_barrier: float | None = None,
    area_barrier_frac: float | None = None,
    fill_target_lo: float | None = None,
    fill_target_hi: float | None = None,
    scale_fair_mode: int | None = None,
    compute_grad: bool = True,
    library_path: Path | None = None,
    auto_build: bool = True,
) -> tuple[float, np.ndarray, dict[str, Any]]:
    """Evaluate XY energy and exact gradient using the native C++17 kernel."""
    lib = load_coopt_library(library_path, auto_build=auto_build)
    if lib is None:
        raise RuntimeError("Native coopt_25d_kernel library could not be loaded or built.")

    pos_arr = np.asarray(pos, dtype=np.float64)
    xy0_arr = np.asarray(xy0, dtype=np.float64)
    n_nodes = len(pos_arr)
    x = np.ascontiguousarray(pos_arr[:, 0], dtype=np.float64)
    y = np.ascontiguousarray(pos_arr[:, 1], dtype=np.float64)
    x0 = np.ascontiguousarray(xy0_arr[:, 0], dtype=np.float64)
    y0 = np.ascontiguousarray(xy0_arr[:, 1], dtype=np.float64)

    topo = _pack_topology(
        n_nodes, members, face_indices, edge2_indices,
        min_face_areas, edge2_target_len, layers, node_z_span,
    )
    _area_target_arr, area_target_ptr = _prepare_area_targets(area_target_per_face, len(face_indices))
    params_c = _build_params_c(
        cfg,
        med_edge_ref=med_edge_ref,
        rms_ref=rms_ref,
        d_min_norm=d_min_norm,
        cycle_decay=1.0,
        optimizer_mode="lbfgs",
        enable_2opt=False,
        final_repair=False,
        w_area_floor=w_area_floor,
        time_budget=-1.0,
        w_area_log=w_area_log,
        w_area_barrier=w_area_barrier,
        area_barrier_frac=area_barrier_frac,
        fill_target_lo=fill_target_lo,
        fill_target_hi=fill_target_hi,
        scale_fair_mode=scale_fair_mode,
    )

    grad_x = np.zeros(n_nodes, dtype=np.float64)
    grad_y = np.zeros(n_nodes, dtype=np.float64)

    req = CooptEvalInputC(
        n_nodes=n_nodes,
        m_faces=len(face_indices),
        m_edges2=len(edge2_indices),
        x=_ptr_double(x),
        y=_ptr_double(y),
        x0=_ptr_double(x0),
        y0=_ptr_double(y0),
        face_offsets=_ptr_int32(topo["face_offsets"]),
        face_nodes=_ptr_int32(topo["face_nodes"]),
        face_layers=_ptr_int32(topo["face_layers"]),
        min_face_areas=_ptr_double(topo["min_face_areas"]),
        e2_u=_ptr_int32(topo["e2_u"]),
        e2_v=_ptr_int32(topo["e2_v"]),
        e2_target=_ptr_double(topo["e2_target"]),
        node_z_lo=_ptr_int32(topo["node_z_lo"]),
        node_z_hi=_ptr_int32(topo["node_z_hi"]),
        params=params_c,
        compute_grad=1 if compute_grad else 0,
        area_target_per_face=area_target_ptr,
    )
    resp = CooptEvalOutputC(
        grad_x=_ptr_double(grad_x),
        grad_y=_ptr_double(grad_y),
    )

    rc = int(lib.coopt_25d_eval_xy(byref(req), byref(resp)))
    if rc != 0:
        raise RuntimeError(f"coopt_25d_eval_xy failed with status {rc}.")

    grad = np.column_stack((grad_x, grad_y)) if compute_grad else np.zeros((0, 2), dtype=np.float64)
    e_area_log = float(resp.e_area_log)
    e_area_barrier = float(resp.e_area_barrier)
    details = {
        "total_energy": float(resp.total_energy),
        "e_shape": float(resp.e_shape),
        "e_area_log": e_area_log,
        "e_area_barrier": e_area_barrier,
        "e_area": e_area_log + e_area_barrier,
        "e_sep": float(resp.e_sep),
        "e_fi": float(resp.e_fi),
        "e_coh": float(resp.e_coh),
        "e_proj": float(resp.e_proj),
        "e_scale": float(resp.e_scale),
        "e_edge2": float(resp.e_edge2),
        "e_anchor": float(resp.e_anchor),
        "invalid_faces": int(resp.invalid_faces),
        "degenerate_faces": int(resp.degenerate_faces),
        "active_sep_pairs": int(resp.active_sep_pairs),
        "active_pen_pairs": int(resp.active_pen_pairs),
        "active_proj_pairs": int(resp.active_proj_pairs),
    }
    return float(resp.total_energy), grad, details


def optimize_xy_coopt_25d(
    xy_norm: np.ndarray,
    xy0_norm: np.ndarray,
    members: list[np.ndarray],
    face_indices: list[int],
    edge2_indices: list[int],
    min_face_areas: np.ndarray,
    edge2_target_len: np.ndarray,
    layers: np.ndarray,
    node_z_span: list[tuple[int, int] | None],
    cfg: Any,
    *,
    med_edge_ref: float,
    rms_ref: float,
    d_min_norm: float,
    cycle_idx: int = 0,
    step_multiplier: float = 1.0,
    optimizer_mode: str = "lbfgs",
    enable_2opt: bool = True,
    final_repair: bool = True,
    time_budget: float = -1.0,
    area_target_per_face: np.ndarray | None = None,
    w_area_log: float | None = None,
    w_area_barrier: float | None = None,
    area_barrier_frac: float | None = None,
    fill_target_lo: float | None = None,
    fill_target_hi: float | None = None,
    scale_fair_mode: int | None = None,
    backend: str = "auto",
    library_path: Path | None = None,
    auto_build: bool = True,
) -> tuple[np.ndarray, list[np.ndarray], dict[str, Any]]:
    """Run XY optimization step via native C++17 kernel or Python fallback.

    backend:
      - 'auto': use native DLL if available (auto-building if enabled), else Python `_xy_step_v2`.
      - 'native': require native DLL (raise RuntimeError if unavailable).
      - 'python': force Python reference `_xy_step_v2`.
    """
    if backend not in ("auto", "native", "python"):
        raise ValueError(f"Unsupported backend: {backend!r}")

    lib = None
    if backend != "python":
        lib = load_coopt_library(library_path, auto_build=auto_build)
        if lib is None and backend == "native":
            raise RuntimeError("Native coopt_25d_kernel library unavailable and backend='native'.")

    if lib is None:
        return _python_fallback_xy_step(
            xy_norm=xy_norm,
            xy0_norm=xy0_norm,
            members=members,
            face_indices=face_indices,
            edge2_indices=edge2_indices,
            min_face_areas=min_face_areas,
            edge2_target_len=edge2_target_len,
            layers=layers,
            node_z_span=node_z_span,
            cfg=cfg,
            med_edge_ref=med_edge_ref,
            rms_ref=rms_ref,
            d_min_norm=d_min_norm,
            cycle_idx=cycle_idx,
            step_multiplier=step_multiplier,
        )

    t0 = time.perf_counter()
    pos_arr = np.asarray(xy_norm, dtype=np.float64)
    xy0_arr = np.asarray(xy0_norm, dtype=np.float64)
    n_nodes = len(pos_arr)
    x_init = np.ascontiguousarray(pos_arr[:, 0], dtype=np.float64)
    y_init = np.ascontiguousarray(pos_arr[:, 1], dtype=np.float64)
    x0 = np.ascontiguousarray(xy0_arr[:, 0], dtype=np.float64)
    y0 = np.ascontiguousarray(xy0_arr[:, 1], dtype=np.float64)

    topo = _pack_topology(
        n_nodes, members, face_indices, edge2_indices,
        min_face_areas, edge2_target_len, layers, node_z_span,
    )
    _area_target_arr, area_target_ptr = _prepare_area_targets(area_target_per_face, len(face_indices))
    cycle_decay = (0.85 ** cycle_idx) * float(step_multiplier)
    params_c = _build_params_c(
        cfg,
        med_edge_ref=med_edge_ref,
        rms_ref=rms_ref,
        d_min_norm=d_min_norm,
        cycle_decay=cycle_decay,
        optimizer_mode=optimizer_mode,
        enable_2opt=enable_2opt,
        final_repair=final_repair,
        w_area_floor=None,
        time_budget=time_budget,
        w_area_log=w_area_log,
        w_area_barrier=w_area_barrier,
        area_barrier_frac=area_barrier_frac,
        fill_target_lo=fill_target_lo,
        fill_target_hi=fill_target_hi,
        scale_fair_mode=scale_fair_mode,
    )

    out_x = np.empty(n_nodes, dtype=np.float64)
    out_y = np.empty(n_nodes, dtype=np.float64)
    out_face_nodes = np.empty(len(topo["face_nodes"]), dtype=np.int32)

    req = CooptXYInputC(
        n_nodes=n_nodes,
        m_faces=len(face_indices),
        m_edges2=len(edge2_indices),
        x_init=_ptr_double(x_init),
        y_init=_ptr_double(y_init),
        x0=_ptr_double(x0),
        y0=_ptr_double(y0),
        face_offsets=_ptr_int32(topo["face_offsets"]),
        face_nodes=_ptr_int32(topo["face_nodes"]),
        face_layers=_ptr_int32(topo["face_layers"]),
        min_face_areas=_ptr_double(topo["min_face_areas"]),
        e2_u=_ptr_int32(topo["e2_u"]),
        e2_v=_ptr_int32(topo["e2_v"]),
        e2_target=_ptr_double(topo["e2_target"]),
        node_z_lo=_ptr_int32(topo["node_z_lo"]),
        node_z_hi=_ptr_int32(topo["node_z_hi"]),
        params=params_c,
        area_target_per_face=area_target_ptr,
    )
    resp = CooptXYOutputC(
        out_x=_ptr_double(out_x),
        out_y=_ptr_double(out_y),
        out_face_nodes=_ptr_int32(out_face_nodes),
    )

    rc = int(lib.coopt_25d_optimize_xy(byref(req), byref(resp)))
    if rc != 0:
        raise RuntimeError(f"coopt_25d_optimize_xy failed with status {rc}.")

    out_xy = np.column_stack((out_x, out_y))
    out_members = [m.copy() for m in members]
    offsets = topo["face_offsets"]
    for a_i, fi in enumerate(face_indices):
        s, e = int(offsets[a_i]), int(offsets[a_i + 1])
        out_members[fi] = out_face_nodes[s:e].astype(np.int64, copy=True)

    info = {
        "backend": "native",
        "optimizer_mode": optimizer_mode,
        "energy_before": float(resp.energy_before),
        "energy_after": float(resp.energy_after),
        "steps_completed": int(resp.steps_completed),
        "line_search_accepted": int(resp.line_search_accepted),
        "line_search_backtracks": int(resp.line_search_backtracks),
        "starrize_applied": int(resp.starrize_applied),
        "two_opt_swaps": int(resp.two_opt_swaps),
        "invalid_faces_after": int(resp.invalid_faces_after),
        "degenerate_faces_after": int(resp.degenerate_faces_after),
        "active_sep_pairs": int(resp.active_sep_pairs),
        "active_pen_pairs": int(resp.active_pen_pairs),
        "active_proj_pairs": int(resp.active_proj_pairs),
        "invalid_faces_before": int(resp.invalid_faces_before),
        "reverted_to_initial": bool(resp.reverted_to_initial),
        "native_elapsed_seconds": float(resp.elapsed_seconds),
        "elapsed_seconds": time.perf_counter() - t0,
    }
    return out_xy, out_members, info


def _python_fallback_xy_step(
    *,
    xy_norm: np.ndarray,
    xy0_norm: np.ndarray,
    members: list[np.ndarray],
    face_indices: list[int],
    edge2_indices: list[int],
    min_face_areas: np.ndarray,
    edge2_target_len: np.ndarray,
    layers: np.ndarray,
    node_z_span: list[tuple[int, int] | None],
    cfg: Any,
    med_edge_ref: float,
    rms_ref: float,
    d_min_norm: float,
    cycle_idx: int,
    step_multiplier: float,
) -> tuple[np.ndarray, list[np.ndarray], dict[str, Any]]:
    from experiments.free_xy_coopt_01.coopt_v2 import _xy_step_v2

    t0 = time.perf_counter()
    n_nodes = len(xy_norm)
    face_sets = [set(map(int, members[fi])) for fi in face_indices]
    vert_to_face_pos: list[list[int]] = [[] for _ in range(n_nodes)]
    for a_i, s in enumerate(face_sets):
        for v in s:
            vert_to_face_pos[v].append(a_i)
    pair_shared: Counter[tuple[int, int]] = Counter()
    for v_faces in vert_to_face_pos:
        lf = len(v_faces)
        if lf < 2:
            continue
        for p in range(lf):
            a = v_faces[p]
            for q in range(p + 1, lf):
                b = v_faces[q]
                pair = (a, b) if a < b else (b, a)
                pair_shared[pair] += 1
    shared_face_pairs = [(a, b, cnt) for (a, b), cnt in pair_shared.items()]
    shared_pair_set = set(pair_shared.keys())

    out_xy, out_members = _xy_step_v2(
        xy_norm=xy_norm,
        xy0_norm=xy0_norm,
        members=members,
        face_indices=face_indices,
        edge2_indices=edge2_indices,
        face_sets=face_sets,
        shared_face_pairs=shared_face_pairs,
        shared_pair_set=shared_pair_set,
        min_face_areas=min_face_areas,
        edge2_target_len=edge2_target_len,
        layers=layers,
        node_z_span=node_z_span,
        cfg=cfg,
        med_edge_ref=med_edge_ref,
        rms_ref=rms_ref,
        d_min_norm=d_min_norm,
        cycle_idx=cycle_idx,
        step_multiplier=step_multiplier,
    )
    return out_xy, out_members, {
        "backend": "python",
        "elapsed_seconds": time.perf_counter() - t0,
    }


# ---------------------------------------------------------------------------
# Fast C++17 Geometry & Graph Kernels (Overlaps, 4-Dir Projection, FI/N(v), DSatur)
# ---------------------------------------------------------------------------

def _pack_faces_from_data(data: dict) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray] | None:
    """Pack node coords and >=3-vertex face rings from a hypergraph dict into contiguous CSR arrays."""
    nodes = data.get("nodes", [])
    hyperedges = data.get("hyperedges", [])
    if not hyperedges:
        return None
    n_nodes = len(nodes)
    id_to_idx: dict[Any, int] = {}
    x = np.empty(n_nodes, dtype=np.float64)
    y = np.empty(n_nodes, dtype=np.float64)
    for i, node in enumerate(nodes):
        nid = node.get("id")
        if nid in id_to_idx:
            return None
        vx = float(node["x"])
        vy = float(node["y"])
        if not (np.isfinite(vx) and np.isfinite(vy)):
            return None
        id_to_idx[nid] = i
        x[i] = vx
        y[i] = vy

    offsets_l: list[int] = [0]
    nodes_l: list[int] = []
    eids_l: list[int] = []
    for ei, edge in enumerate(hyperedges):
        raw_nodes = edge.get("nodes", ())
        if len(raw_nodes) < 3:
            for nid in raw_nodes:
                if nid not in id_to_idx:
                    return None
            continue
        start_len = len(nodes_l)
        for nid in raw_nodes:
            idx = id_to_idx.get(nid)
            if idx is None:
                return None
            nodes_l.append(idx)
        offsets_l.append(len(nodes_l))
        eids_l.append(ei)

    return (
        x,
        y,
        np.asarray(offsets_l, dtype=np.int32),
        np.asarray(nodes_l, dtype=np.int32),
        np.asarray(eids_l, dtype=np.int32),
    )


def _build_shapely_poly_from_csr(
    x: np.ndarray,
    y: np.ndarray,
    face_offsets: np.ndarray,
    face_nodes: np.ndarray,
    a: int,
):
    from shapely.geometry import Polygon

    s = int(face_offsets[a])
    e = int(face_offsets[a + 1])
    pts: list[tuple[float, float]] = []
    for idx in range(s, e):
        v = int(face_nodes[idx])
        pt = (float(x[v]), float(y[v]))
        if not pts or pts[-1] != pt:
            pts.append(pt)
    if len(pts) > 1 and pts[-1] == pts[0]:
        pts.pop()
    if len(pts) < 3:
        return None
    poly = Polygon(pts)
    if not poly.is_valid:
        poly = poly.buffer(0)
    if poly is None or poly.is_empty:
        return None
    return poly


def extract_overlaps_native(
    x: np.ndarray,
    y: np.ndarray,
    face_offsets: np.ndarray,
    face_nodes: np.ndarray,
    face_edge_ids: np.ndarray,
    *,
    area_tol: float = 1e-9,
    library_path: Path | None = None,
    auto_build: bool = True,
) -> tuple[tuple[int, int], ...]:
    """Extract exact overlapping face pairs using C++17 sweep-and-prune + triangulation.

    Any borderline or non-simple face pairs are resolved via Shapely for 100% parity.
    """
    m_faces = len(face_edge_ids)
    if m_faces < 2:
        return ()

    lib = load_coopt_library(library_path, auto_build=auto_build)
    if lib is None or not hasattr(lib, "coopt_25d_extract_overlaps"):
        raise RuntimeError("Native coopt_25d_extract_overlaps entry point unavailable.")

    xa = np.ascontiguousarray(x, dtype=np.float64)
    ya = np.ascontiguousarray(y, dtype=np.float64)
    fo = np.ascontiguousarray(face_offsets, dtype=np.int32)
    fn = np.ascontiguousarray(face_nodes, dtype=np.int32)
    fe = np.ascontiguousarray(face_edge_ids, dtype=np.int32)
    n_nodes = len(xa)

    max_pairs = max(4096, m_faces * 16)
    max_unc = max(256, m_faces * 2)
    pair_cnt = c_int32(0)
    unc_cnt = c_int32(0)

    for _attempt in range(2):
        out_a = np.empty(max_pairs, dtype=np.int32)
        out_b = np.empty(max_pairs, dtype=np.int32)
        unc_a = np.empty(max_unc, dtype=np.int32)
        unc_b = np.empty(max_unc, dtype=np.int32)
        rc = int(lib.coopt_25d_extract_overlaps(
            n_nodes, m_faces,
            _ptr_double(xa), _ptr_double(ya),
            _ptr_int32(fo), _ptr_int32(fn), _ptr_int32(fe),
            float(area_tol),
            max_pairs, _ptr_int32(out_a), _ptr_int32(out_b), byref(pair_cnt),
            max_unc, _ptr_int32(unc_a), _ptr_int32(unc_b), byref(unc_cnt),
        ))
        if rc == 0:
            break
        if rc == 3:
            max_pairs = max(max_pairs, int(pair_cnt.value) + 16)
            max_unc = max(max_unc, int(unc_cnt.value) + 16)
            continue
        raise RuntimeError(f"coopt_25d_extract_overlaps failed with status {rc}.")

    pc = int(pair_cnt.value)
    uc = int(unc_cnt.value)
    if uc == 0:
        if pc == 0:
            return ()
        return tuple(zip(out_a[:pc].tolist(), out_b[:pc].tolist()))

    # Resolve only the few uncertain pairs with Shapely
    eid_to_face = {int(fe[a]): a for a in range(m_faces)}
    poly_cache: dict[int, Any] = {}

    def _get_poly(eid: int):
        if eid not in poly_cache:
            a = eid_to_face[eid]
            p = _build_shapely_poly_from_csr(xa, ya, fo, fn, a)
            poly_cache[eid] = p if (p is not None and p.area > area_tol) else None
        return poly_cache[eid]

    pairs_set = set(zip(out_a[:pc].tolist(), out_b[:pc].tolist()))
    for ea, eb in zip(unc_a[:uc].tolist(), unc_b[:uc].tolist()):
        pa = _get_poly(ea)
        pb = _get_poly(eb)
        if pa is not None and pb is not None and pa.intersects(pb) and pa.intersection(pb).area > area_tol:
            pairs_set.add((ea, eb) if ea < eb else (eb, ea))
    return tuple(sorted(pairs_set))


def extract_overlaps_fast(
    data: dict,
    *,
    area_tol: float = 1e-9,
    library_path: Path | None = None,
    auto_build: bool = True,
) -> tuple[tuple[int, int], ...]:
    """Fast overlap extraction from hypergraph dict using C++17 (with Shapely fallback)."""
    packed = _pack_faces_from_data(data)
    if packed is None:
        return ()
    x, y, fo, fn, fe = packed
    if len(fe) < 2:
        return ()
    try:
        return extract_overlaps_native(
            x, y, fo, fn, fe,
            area_tol=area_tol,
            library_path=library_path,
            auto_build=auto_build,
        )
    except Exception:
        # Pure Shapely fallback matching exact area_tol
        import shapely
        from shapely.strtree import STRtree

        polys = []
        eids = []
        for a in range(len(fe)):
            p = _build_shapely_poly_from_csr(x, y, fo, fn, a)
            if p is not None and p.area > area_tol:
                polys.append(p)
                eids.append(int(fe[a]))
        if len(polys) < 2:
            return ()
        arr = np.asarray(polys, dtype=object)
        left, right = STRtree(arr).query(arr, predicate="intersects")
        keep = left < right
        left, right = left[keep], right[keep]
        if not len(left):
            return ()
        areas = shapely.area(shapely.intersection(arr[left], arr[right]))
        hits = np.flatnonzero(areas > area_tol)
        return tuple(sorted((min(eids[int(left[k])], eids[int(right[k])]), max(eids[int(left[k])], eids[int(right[k])])) for k in hits))


def build_projection_tables_native(
    x: np.ndarray,
    y: np.ndarray,
    face_offsets: np.ndarray,
    face_nodes: np.ndarray,
    face_edge_ids: np.ndarray,
    n_edges: int,
    *,
    cap: int,
    proj_mode: str = "4dir",
    area_eps: float = 1e-12,
    library_path: Path | None = None,
    auto_build: bool = True,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, int, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Build projection conflict table and CSR adjacency in C++17 (with exact Shapely fallback for uncertain entries)."""
    if proj_mode not in ("4dir", "single"):
        raise ValueError(f"Unknown proj_mode: {proj_mode!r}")
    mode_id = 0 if proj_mode == "4dir" else 1
    out_w = cap if mode_id == 0 else (2 * cap - 1)
    proj_offset = 0 if mode_id == 0 else (cap - 1)

    m_faces = len(face_edge_ids)
    if m_faces < 2 or cap < 1:
        empty_i64 = np.empty(0, dtype=np.int64)
        empty_i32 = np.empty(0, dtype=np.int32)
        return (
            empty_i64,
            empty_i64,
            np.zeros((0, max(1, out_w)), dtype=np.int32),
            proj_offset,
            np.zeros(n_edges + 1, dtype=np.int32),
            empty_i32,
            empty_i32,
            empty_i32,
        )

    lib = load_coopt_library(library_path, auto_build=auto_build)
    if lib is None or not hasattr(lib, "coopt_25d_build_projection_tables"):
        raise RuntimeError("Native coopt_25d_build_projection_tables entry point unavailable.")

    xa = np.ascontiguousarray(x, dtype=np.float64)
    ya = np.ascontiguousarray(y, dtype=np.float64)
    fo = np.ascontiguousarray(face_offsets, dtype=np.int32)
    fn = np.ascontiguousarray(face_nodes, dtype=np.int32)
    fe = np.ascontiguousarray(face_edge_ids, dtype=np.int32)
    n_nodes = len(xa)

    max_pairs = max(8192, m_faces * 80)
    max_unc = max(512, m_faces * 4)
    pair_cnt = c_int32(0)
    unc_cnt = c_int32(0)

    for _attempt in range(2):
        out_pa = np.empty(max_pairs, dtype=np.int32)
        out_pb = np.empty(max_pairs, dtype=np.int32)
        out_tbl = np.empty((max_pairs, out_w), dtype=np.int32)
        unc_az = np.empty(max_unc, dtype=np.int32)
        unc_fa = np.empty(max_unc, dtype=np.int32)
        unc_fb = np.empty(max_unc, dtype=np.int32)
        unc_dz = np.empty(max_unc, dtype=np.int32)
        rc = int(lib.coopt_25d_build_projection_tables(
            n_nodes, m_faces,
            _ptr_double(xa), _ptr_double(ya),
            _ptr_int32(fo), _ptr_int32(fn), _ptr_int32(fe),
            int(cap), mode_id, float(area_eps),
            max_pairs, _ptr_int32(out_pa), _ptr_int32(out_pb), _ptr_int32(out_tbl), byref(pair_cnt),
            max_unc, _ptr_int32(unc_az), _ptr_int32(unc_fa), _ptr_int32(unc_fb), _ptr_int32(unc_dz), byref(unc_cnt),
        ))
        if rc == 0:
            break
        if rc == 3:
            max_pairs = max(max_pairs, int(pair_cnt.value) + 16)
            max_unc = max(max_unc, int(unc_cnt.value) + 16)
            continue
        raise RuntimeError(f"coopt_25d_build_projection_tables failed with status {rc}.")

    pc = int(pair_cnt.value)
    uc = int(unc_cnt.value)
    pa = out_pa[:pc].copy()
    pb = out_pb[:pc].copy()
    tbl = out_tbl[:pc].copy()

    if uc > 0:
        import math
        import shapely
        from shapely.affinity import affine_transform

        # Normalize coordinates identically to C++ & solve_layers_compact._extract_normalized_faces
        cx = 0.5 * (float(xa.max()) + float(xa.min()))
        cy = 0.5 * (float(ya.max()) + float(ya.min()))
        span = max(float(np.ptp(xa)), float(np.ptp(ya))) or 1.0
        nxa = (xa - cx) / span
        nya = (ya - cy) / span

        pitch = math.radians(35.0)
        z_step_norm = math.cos(pitch) / 100.0
        mats = []
        for az_deg in (45.0, 135.0):
            yaw = math.radians(az_deg)
            mats.append([
                -math.sin(yaw), math.cos(yaw),
                -math.cos(yaw) * math.sin(pitch), -math.sin(yaw) * math.sin(pitch),
                0.0, 0.0,
            ])

        poly_cache: dict[tuple[int, int], Any] = {}

        def _get_proj_poly(az: int, f_idx: int):
            key = (az, f_idx)
            if key not in poly_cache:
                base = _build_shapely_poly_from_csr(nxa, nya, fo, fn, f_idx)
                if base is not None and base.area > 0.0:
                    poly_cache[key] = affine_transform(base, mats[az])
                else:
                    poly_cache[key] = None
            return poly_cache[key]

        keys_sorted = (pa.astype(np.int64) << 32) | pb.astype(np.int64)
        mid = cap - 1
        extra_rows: dict[tuple[int, int], np.ndarray] = {}
        for idx in range(uc):
            az = int(unc_az[idx])
            fa = int(unc_fa[idx])
            fb = int(unc_fb[idx])
            dz = int(unc_dz[idx])
            p_a = _get_proj_poly(az, fa)
            p_b = _get_proj_poly(az, fb)
            if p_a is None or p_b is None:
                continue
            sh = dz * z_step_norm
            shifted = shapely.transform(p_a, lambda c, s=sh: c + np.array([0.0, s]))
            if shifted.intersects(p_b) and shifted.intersection(p_b).area > area_eps:
                ea = int(fe[fa])
                eb = int(fe[fb])
                k64 = (ea << 32) | eb
                pos = int(np.searchsorted(keys_sorted, k64))
                if pos < pc and int(keys_sorted[pos]) == k64:
                    row = tbl[pos]
                else:
                    pair_key = (ea, eb)
                    row = extra_rows.get(pair_key)
                    if row is None:
                        row = np.zeros(out_w, dtype=np.int32)
                        extra_rows[pair_key] = row
                if mode_id == 0:
                    d = abs(dz)
                    row[d] += 2 if d == 0 else 1
                else:
                    row[dz + mid] = 1

        if extra_rows:
            ex_keys = sorted(extra_rows.keys())
            ex_pa = np.array([k[0] for k in ex_keys], dtype=np.int32)
            ex_pb = np.array([k[1] for k in ex_keys], dtype=np.int32)
            ex_tbl = np.vstack([extra_rows[k] for k in ex_keys]).astype(np.int32, copy=False)
            if pc == 0:
                pa, pb, tbl = ex_pa, ex_pb, ex_tbl
            else:
                all_pa = np.concatenate([pa, ex_pa])
                all_pb = np.concatenate([pb, ex_pb])
                all_tbl = np.vstack([tbl, ex_tbl])
                all_k = (all_pa.astype(np.int64) << 32) | all_pb.astype(np.int64)
                ord_k = np.argsort(all_k, kind="mergesort")
                pa = all_pa[ord_k]
                pb = all_pb[ord_k]
                tbl = all_tbl[ord_k]

    n_pairs = len(pa)
    adj_offsets = np.zeros(n_edges + 1, dtype=np.int32)
    adj_neighbors = np.empty(2 * n_pairs, dtype=np.int32)
    adj_rows = np.empty(2 * n_pairs, dtype=np.int32)
    adj_is_left = np.empty(2 * n_pairs, dtype=np.int32)
    if n_pairs > 0:
        pa_c = np.ascontiguousarray(pa, dtype=np.int32)
        pb_c = np.ascontiguousarray(pb, dtype=np.int32)
        rc_csr = int(lib.coopt_25d_build_proj_csr(
            int(n_edges), int(n_pairs),
            _ptr_int32(pa_c), _ptr_int32(pb_c),
            _ptr_int32(adj_offsets), _ptr_int32(adj_neighbors),
            _ptr_int32(adj_rows), _ptr_int32(adj_is_left),
        ))
        if rc_csr != 0:
            raise RuntimeError(f"coopt_25d_build_proj_csr failed with status {rc_csr}.")

    return (
        np.ascontiguousarray(pa, dtype=np.int64),
        np.ascontiguousarray(pb, dtype=np.int64),
        np.ascontiguousarray(tbl, dtype=np.int32),
        proj_offset,
        adj_offsets,
        adj_neighbors,
        adj_rows,
        adj_is_left,
    )


def point_in_faces_native(
    x: np.ndarray,
    y: np.ndarray,
    face_offsets: np.ndarray,
    face_nodes: np.ndarray,
    *,
    area_tol: float = 1e-9,
    library_path: Path | None = None,
    auto_build: bool = True,
) -> dict[str, Any]:
    """Compute face areas, strict nonmember point-in-face incidences, and false-inclusion counts in C++17."""
    m_faces = max(0, len(face_offsets) - 1)
    if m_faces == 0:
        return {
            "face_areas": np.zeros(0, dtype=np.float64),
            "strict_node": np.zeros(0, dtype=np.int32),
            "strict_face": np.zeros(0, dtype=np.int32),
            "contains_count": 0,
            "covers_count": 0,
        }

    lib = load_coopt_library(library_path, auto_build=auto_build)
    if lib is None or not hasattr(lib, "coopt_25d_point_in_faces"):
        raise RuntimeError("Native coopt_25d_point_in_faces entry point unavailable.")

    xa = np.ascontiguousarray(x, dtype=np.float64)
    ya = np.ascontiguousarray(y, dtype=np.float64)
    fo = np.ascontiguousarray(face_offsets, dtype=np.int32)
    fn = np.ascontiguousarray(face_nodes, dtype=np.int32)
    n_nodes = len(xa)

    face_areas = np.zeros(m_faces, dtype=np.float64)
    max_strict = max(4096, n_nodes * 8)
    max_unc = max(512, n_nodes * 2)
    strict_cnt = c_int32(0)
    cover_only_cnt = c_int32(0)
    unc_cnt = c_int32(0)

    for _attempt in range(2):
        strict_n = np.empty(max_strict, dtype=np.int32)
        strict_f = np.empty(max_strict, dtype=np.int32)
        unc_n = np.empty(max_unc, dtype=np.int32)
        unc_f = np.empty(max_unc, dtype=np.int32)
        rc = int(lib.coopt_25d_point_in_faces(
            n_nodes, m_faces,
            _ptr_double(xa), _ptr_double(ya),
            _ptr_int32(fo), _ptr_int32(fn),
            float(area_tol), _ptr_double(face_areas),
            max_strict, _ptr_int32(strict_n), _ptr_int32(strict_f), byref(strict_cnt), byref(cover_only_cnt),
            max_unc, _ptr_int32(unc_n), _ptr_int32(unc_f), byref(unc_cnt),
        ))
        if rc == 0:
            break
        if rc == 3:
            max_strict = max(max_strict, int(strict_cnt.value) + 16)
            max_unc = max(max_unc, int(unc_cnt.value) + 16)
            continue
        raise RuntimeError(f"coopt_25d_point_in_faces failed with status {rc}.")

    sc = int(strict_cnt.value)
    uc = int(unc_cnt.value)
    sn_out = strict_n[:sc]
    sf_out = strict_f[:sc]
    extra_sn: list[int] = []
    extra_sf: list[int] = []
    cover_only = int(cover_only_cnt.value)

    # Resolve any uncertain face areas or boundary points via Shapely
    neg_area_faces = np.flatnonzero(face_areas < 0.0)
    poly_cache: dict[int, Any] = {}

    def _get_poly(a: int):
        if a not in poly_cache:
            poly_cache[a] = _build_shapely_poly_from_csr(xa, ya, fo, fn, a)
        return poly_cache[a]

    for a in neg_area_faces.tolist():
        p = _get_poly(a)
        face_areas[a] = float(p.area) if (p is not None and p.area > area_tol) else 0.0

    if uc > 0:
        from shapely.geometry import Point

        for v, a in zip(unc_n[:uc].tolist(), unc_f[:uc].tolist()):
            p = _get_poly(a)
            if p is None or p.is_empty:
                continue
            pt = Point(float(xa[v]), float(ya[v]))
            if p.contains(pt):
                extra_sn.append(v)
                extra_sf.append(a)
            elif p.covers(pt):
                cover_only += 1

    if extra_sn:
        sn_out = np.concatenate([sn_out, np.asarray(extra_sn, dtype=np.int32)])
        sf_out = np.concatenate([sf_out, np.asarray(extra_sf, dtype=np.int32)])
    else:
        sn_out = sn_out.copy()
        sf_out = sf_out.copy()

    contains_count = int(len(sn_out))
    return {
        "face_areas": face_areas,
        "strict_node": sn_out,
        "strict_face": sf_out,
        "contains_count": contains_count,
        "covers_count": contains_count + cover_only,
    }


def dsatur_coloring_native(
    n_vertices: int,
    overlaps: tuple[tuple[int, int], ...] | list[tuple[int, int]],
    *,
    library_path: Path | None = None,
    auto_build: bool = True,
) -> np.ndarray:
    """Exact DSatur coloring matching solve_layers.dsatur_coloring via C++17 (with Python fallback)."""
    if n_vertices == 0:
        return np.zeros(0, dtype=np.int64)
    if not overlaps:
        return np.zeros(n_vertices, dtype=np.int64)

    lib = load_coopt_library(library_path, auto_build=auto_build)
    if lib is not None and hasattr(lib, "coopt_25d_dsatur_coloring"):
        arr = np.asarray(overlaps, dtype=np.int32)
        eu = np.ascontiguousarray(arr[:, 0], dtype=np.int32)
        ev = np.ascontiguousarray(arr[:, 1], dtype=np.int32)
        out = np.empty(n_vertices, dtype=np.int32)
        rc = int(lib.coopt_25d_dsatur_coloring(
            int(n_vertices), int(len(eu)), _ptr_int32(eu), _ptr_int32(ev), _ptr_int32(out),
        ))
        if rc == 0:
            return out.astype(np.int64, copy=False)

    from solve_layers import dsatur_coloring

    cols = dsatur_coloring(n_vertices, overlaps)
    return np.array([cols[i] for i in range(n_vertices)], dtype=np.int64)
