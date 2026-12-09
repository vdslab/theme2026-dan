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

COOPT_ABI_VERSION = 1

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
    """Locate `coopt_25d_kernel` DLL/.so in current worktree or git common repo."""
    candidates: list[Path] = [default_library_path()]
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
            candidates.append(default_output_path(common_native, target="coopt_25d_kernel"))
    except Exception:
        pass
    for path in candidates:
        if path.is_file():
            return path
    return None


def build_coopt_library(*, force: bool = False, compiler: str | None = None, output: Path | None = None) -> Path:
    """Build `coopt_25d_kernel` shared library if missing, stale, or forced."""
    out_path = output.resolve() if output is not None else default_library_path()
    if not force and out_path.is_file():
        if out_path.stat().st_mtime >= _source_mtime():
            return out_path
    built = build_target("coopt_25d_kernel", NATIVE_DIR, compiler=compiler, output=out_path)
    _LIBRARY_CACHE.pop(built.resolve(), None)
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

    _LIBRARY_CACHE[resolved] = lib
    return lib


def load_coopt_library(
    library_path: Path | None = None,
    *,
    auto_build: bool = False,
    force_rebuild: bool = False,
) -> CDLL | None:
    """Load `coopt_25d_kernel` DLL/.so with optional automatic build."""
    if force_rebuild:
        target_path = build_coopt_library(force=True, output=library_path)
        return _bind_library(target_path)

    if library_path is not None:
        p = Path(library_path)
        if not p.is_file():
            if auto_build:
                p = build_coopt_library(force=False, output=p)
            else:
                return None
        elif auto_build and p.stat().st_mtime < _source_mtime():
            p = build_coopt_library(force=True, output=p)
        return _bind_library(p)

    local_default = default_library_path()
    if auto_build:
        try:
            built = build_coopt_library(force=False, output=local_default)
            return _bind_library(built)
        except Exception:
            pass

    found = resolve_coopt_library()
    if found is None:
        return None
    try:
        return _bind_library(found)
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
    )
    resp = CooptEvalOutputC(
        grad_x=_ptr_double(grad_x),
        grad_y=_ptr_double(grad_y),
    )

    rc = int(lib.coopt_25d_eval_xy(byref(req), byref(resp)))
    if rc != 0:
        raise RuntimeError(f"coopt_25d_eval_xy failed with status {rc}.")

    grad = np.column_stack((grad_x, grad_y)) if compute_grad else np.zeros((0, 2), dtype=np.float64)
    details = {
        "total_energy": float(resp.total_energy),
        "e_shape": float(resp.e_shape),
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
