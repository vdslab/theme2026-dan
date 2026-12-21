"""ctypes binding and build helper for the sparse C++17 Layer-Pressure Co-Unfolding kernel."""

from __future__ import annotations

from ctypes import (
    CDLL,
    POINTER,
    Structure,
    byref,
    c_double,
    c_int32,
    c_uint8,
    c_void_p,
)
from itertools import groupby
from pathlib import Path
import shutil
import subprocess
import sys
from typing import Any, Sequence

import numpy as np


LIBRARY_DIRECTORY = Path(__file__).with_name("build")
LIBRARY_NAME = {
    "win32": "co_unfold_kernel.dll",
    "darwin": "libco_unfold_kernel.dylib",
}.get(sys.platform, "libco_unfold_kernel.so")
DEFAULT_LIBRARY = LIBRARY_DIRECTORY / LIBRARY_NAME
SOURCE_PATH = Path(__file__).with_name("co_unfold_kernel.cpp")
HEADER_PATH = Path(__file__).with_name("co_unfold_kernel.h")

TERM_NAMES: tuple[str, ...] = (
    "sep_2d",
    "void_target",
    "void_grid",
    "canopy_proj",
    "shape_arap_reg",
    "guard_soft",
    "box_canvas",
    "anchor_ref",
)

IntPointer = POINTER(c_int32)
DoublePointer = POINTER(c_double)
UInt8Pointer = POINTER(c_uint8)


class CoUnfoldEvalInput(Structure):
    _fields_ = [
        ("xy", DoublePointer),
        # Term (1)
        ("pair_count", c_int32),
        ("pair_a", IntPointer),
        ("pair_b", IntPointer),
        ("pair_weight", DoublePointer),
        ("pair_margin", DoublePointer),
        ("w_sep", c_double),
        # Term (2)
        ("w_void", c_double),
        ("w_tgt", c_double),
        ("w_grid", c_double),
        ("face_pressure", DoublePointer),
        ("face_target_xy", DoublePointer),
        ("has_target", UInt8Pointer),
        ("grid_res", c_int32),
        ("grid_xmin", c_double),
        ("grid_xmax", c_double),
        ("grid_ymin", c_double),
        ("grid_ymax", c_double),
        ("rho_grid", DoublePointer),
        # Term (3)
        ("w_can", c_double),
        ("delta_vis", c_double),
        ("elevation_deg", c_double),
        ("face_z", DoublePointer),
        ("can_pair_count", c_int32),
        ("can_u", IntPointer),
        ("can_v", IntPointer),
        ("can_weight", DoublePointer),
        # Term (4a)
        ("w_rigid", c_double),
        ("reg_blend", DoublePointer),
        ("face_target_area", DoublePointer),
        # Term (4b)
        ("w_guard", c_double),
        ("w_flip_mult", c_double),
        ("min_edge_len", c_double),
        ("face_area_min", DoublePointer),
        ("face_area_max", DoublePointer),
        ("prox_pair_count", c_int32),
        ("prox_a", IntPointer),
        ("prox_b", IntPointer),
        ("min_vertex_dist", c_double),
        # Term (5)
        ("w_box", c_double),
        ("box_xmin", c_double),
        ("box_xmax", c_double),
        ("box_ymin", c_double),
        ("box_ymax", c_double),
        # Term (6)
        ("w_anc", c_double),
    ]


def _find_compiler(compiler: str | Path | None = None) -> str:
    if compiler is not None:
        return str(compiler)
    candidates = ["g++", "c++"]
    if sys.platform == "win32":
        candidates.insert(0, r"C:\MinGW\bin\g++.exe")
    for cand in candidates:
        p = Path(cand)
        if p.is_file():
            return str(p)
        resolved = shutil.which(cand)
        if resolved:
            return resolved
    raise FileNotFoundError(
        "C++17 compiler (g++) not found. Install MinGW-w64 g++ or pass compiler=..."
    )


def build_co_unfold_library(
    output_path: str | Path | None = None,
    *,
    compiler: str | Path | None = None,
    extra_flags: Sequence[str] = (),
) -> Path:
    """Compile native/co_unfold_kernel.cpp into a shared library."""
    out = Path(output_path) if output_path is not None else DEFAULT_LIBRARY
    out.parent.mkdir(parents=True, exist_ok=True)
    cxx = _find_compiler(compiler)
    cmd = [cxx, "-O3", "-DNDEBUG", "-std=c++17", "-Wall", "-Wextra"]
    if sys.platform == "win32":
        cmd.extend(["-shared", "-static-libstdc++", "-static-libgcc"])
    elif sys.platform == "darwin":
        cmd.append("-dynamiclib")
    else:
        cmd.extend(["-fPIC", "-shared"])
    cmd.extend(extra_flags)
    cmd.extend(["-o", str(out), str(SOURCE_PATH)])
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        raise RuntimeError(
            f"Failed to compile {SOURCE_PATH} (exit {proc.returncode}):\n"
            f"CMD: {' '.join(cmd)}\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
        )
    return out


def find_co_unfold_library(
    library_path: str | Path | None = None,
    *,
    auto_build: bool = False,
) -> Path:
    """Locate built co_unfold_kernel shared library, optionally building if absent."""
    path = Path(library_path) if library_path is not None else DEFAULT_LIBRARY
    if path.is_file():
        return path
    if auto_build:
        return build_co_unfold_library(path)
    raise FileNotFoundError(
        f"Native co_unfold_kernel library not found at {path}. "
        f"Build it via native.co_unfold_kernel.build_co_unfold_library()."
    )


def _as_optional_f64(arr: Any, expected_len: int | None = None):
    if arr is None:
        return None, DoublePointer()
    out = np.ascontiguousarray(arr, dtype=np.float64).ravel()
    if expected_len is not None and len(out) != expected_len:
        raise ValueError(f"Expected float64 array of length {expected_len}, got {len(out)}.")
    return out, out.ctypes.data_as(DoublePointer)


def _as_optional_i32(arr: Any, expected_len: int | None = None):
    if arr is None:
        return None, IntPointer()
    out = np.ascontiguousarray(arr, dtype=np.int32).ravel()
    if expected_len is not None and len(out) != expected_len:
        raise ValueError(f"Expected int32 array of length {expected_len}, got {len(out)}.")
    return out, out.ctypes.data_as(IntPointer)


def _as_optional_u8(arr: Any, expected_len: int | None = None):
    if arr is None:
        return None, UInt8Pointer()
    out = np.ascontiguousarray(arr, dtype=np.uint8).ravel()
    if expected_len is not None and len(out) != expected_len:
        raise ValueError(f"Expected uint8 array of length {expected_len}, got {len(out)}.")
    return out, out.ctypes.data_as(UInt8Pointer)


def extract_csr_from_hypergraph(
    data: dict[str, Any],
) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """Extract (face_offsets, face_nodes, ref_xy[N, 2], s_ref) from hypergraph JSON."""
    nodes = data.get("nodes", ())
    hyperedges = data.get("hyperedges", ())
    if not nodes:
        raise ValueError("Hypergraph contains no nodes.")
    node_idx = {node["id"]: idx for idx, node in enumerate(nodes)}
    ref_xy = np.array(
        [[float(node["x"]), float(node["y"])] for node in nodes],
        dtype=np.float64,
    )
    span_x = float(np.ptp(ref_xy[:, 0]))
    span_y = float(np.ptp(ref_xy[:, 1]))
    s_ref = max(span_x, span_y) or 1.0

    offsets = [0]
    flat_nodes: list[int] = []
    for edge in hyperedges:
        ring = [node_idx[nid] for nid, _ in groupby(edge.get("nodes", ()))]
        if len(ring) > 1 and ring[-1] == ring[0]:
            ring.pop()
        flat_nodes.extend(ring)
        offsets.append(len(flat_nodes))
    return (
        np.ascontiguousarray(offsets, dtype=np.int32),
        np.ascontiguousarray(flat_nodes, dtype=np.int32),
        np.ascontiguousarray(ref_xy, dtype=np.float64),
        s_ref,
    )


class CoUnfoldKernel:
    """Reusable C++17 evaluator for Layer-Pressure-Driven Global XY-Z Co-Unfolding."""

    def __init__(
        self,
        face_offsets: Sequence[int] | np.ndarray,
        face_nodes: Sequence[int] | np.ndarray,
        ref_xy: np.ndarray,
        *,
        frozen_mask: Sequence[int] | np.ndarray | None = None,
        s_ref: float | None = None,
        n_dirs_2d: int = 64,
        n_dirs_proj: int = 16,
        library_path: str | Path | None = None,
        auto_build: bool = False,
    ):
        path = find_co_unfold_library(library_path, auto_build=auto_build)
        self._lib = CDLL(str(path.resolve(strict=True)))

        abi_fn = self._lib.co_unfold_abi_version
        abi_fn.argtypes = ()
        abi_fn.restype = c_int32
        if abi_fn() != 1:
            raise RuntimeError(f"Unsupported co_unfold_kernel ABI version in {path}.")

        self._create = self._lib.co_unfold_create
        self._create.argtypes = (
            c_int32, c_int32, IntPointer, IntPointer, DoublePointer,
            UInt8Pointer, c_double, c_int32, c_int32,
        )
        self._create.restype = c_void_p

        self._destroy = self._lib.co_unfold_destroy
        self._destroy.argtypes = (c_void_p,)
        self._destroy.restype = None

        self._evaluate = self._lib.co_unfold_evaluate
        self._evaluate.argtypes = (
            c_void_p, POINTER(CoUnfoldEvalInput),
            DoublePointer, DoublePointer, DoublePointer,
        )
        self._evaluate.restype = c_int32

        ref_arr = np.ascontiguousarray(ref_xy, dtype=np.float64)
        if ref_arr.ndim == 2:
            if ref_arr.shape[1] != 2:
                raise ValueError(f"ref_xy must have shape (N, 2) or (2*N,), got {ref_arr.shape}.")
            n_nodes = int(ref_arr.shape[0])
            ref_2d = ref_arr
            ref_flat = ref_arr.ravel()
        elif ref_arr.ndim == 1 and len(ref_arr) % 2 == 0:
            n_nodes = int(len(ref_arr) // 2)
            ref_flat = ref_arr
            ref_2d = ref_arr.reshape(n_nodes, 2)
        else:
            raise ValueError(f"Invalid ref_xy shape: {ref_arr.shape}.")

        offsets_arr = np.ascontiguousarray(face_offsets, dtype=np.int32).ravel()
        nodes_arr = np.ascontiguousarray(face_nodes, dtype=np.int32).ravel()
        if len(offsets_arr) < 1:
            raise ValueError("face_offsets must have length n_faces + 1.")
        n_faces = int(len(offsets_arr) - 1)

        if s_ref is None:
            s_ref_val = max(float(np.ptp(ref_2d[:, 0])), float(np.ptp(ref_2d[:, 1]))) or 1.0
        else:
            s_ref_val = float(s_ref)
        if s_ref_val <= 0.0:
            raise ValueError("s_ref must be strictly positive.")

        frozen_arr, frozen_ptr = _as_optional_u8(frozen_mask, n_nodes)
        self.n_nodes = n_nodes
        self.n_faces = n_faces
        self.s_ref = s_ref_val
        self.n_dirs_2d = int(n_dirs_2d)
        self.n_dirs_proj = int(n_dirs_proj)
        self._handle: c_void_p | None = None

        handle = self._create(
            n_nodes,
            n_faces,
            offsets_arr.ctypes.data_as(IntPointer),
            nodes_arr.ctypes.data_as(IntPointer) if len(nodes_arr) else IntPointer(),
            ref_flat.ctypes.data_as(DoublePointer),
            frozen_ptr,
            s_ref_val,
            self.n_dirs_2d,
            self.n_dirs_proj,
        )
        if not handle:
            raise RuntimeError("Native co_unfold_create returned NULL (invalid inputs).")
        self._handle = handle
        self._keepalive = (offsets_arr, nodes_arr, ref_flat, frozen_arr)

    @classmethod
    def from_hypergraph(
        cls,
        data: dict[str, Any],
        *,
        frozen_mask: Sequence[int] | np.ndarray | None = None,
        s_ref: float | None = None,
        n_dirs_2d: int = 64,
        n_dirs_proj: int = 16,
        library_path: str | Path | None = None,
        auto_build: bool = False,
    ) -> "CoUnfoldKernel":
        offsets, nodes, ref_xy, auto_s_ref = extract_csr_from_hypergraph(data)
        return cls(
            offsets,
            nodes,
            ref_xy,
            frozen_mask=frozen_mask,
            s_ref=auto_s_ref if s_ref is None else s_ref,
            n_dirs_2d=n_dirs_2d,
            n_dirs_proj=n_dirs_proj,
            library_path=library_path,
            auto_build=auto_build,
        )

    def close(self) -> None:
        if getattr(self, "_handle", None):
            self._destroy(self._handle)
            self._handle = None

    def __del__(self) -> None:
        self.close()

    def __enter__(self) -> "CoUnfoldKernel":
        return self

    def __exit__(self, exc_type, exc_val, exc_tb) -> None:
        self.close()

    def evaluate(
        self,
        xy: np.ndarray,
        *,
        # Term (1): Dynamic sparse active-pair 64-dir support separation
        pair_a: Sequence[int] | np.ndarray | None = None,
        pair_b: Sequence[int] | np.ndarray | None = None,
        pair_weight: Sequence[float] | np.ndarray | None = None,
        pair_margin: Sequence[float] | np.ndarray | None = None,
        w_sep: float = 1.0,
        # Term (2): Symmetry-breaking void potential
        w_void: float = 0.0,
        w_tgt: float = 1.0,
        w_grid: float = 1.0,
        face_pressure: Sequence[float] | np.ndarray | None = None,
        face_target_xy: np.ndarray | None = None,
        has_target: Sequence[int] | np.ndarray | None = None,
        rho_grid: np.ndarray | None = None,
        grid_bounds: tuple[float, float, float, float] | None = None,
        # Term (3): 4-azimuth oblique-projection shifted 16-dir separation
        w_can: float = 0.0,
        delta_vis: float = 0.01,
        elevation_deg: float = 35.0,
        face_z: Sequence[float] | np.ndarray | None = None,
        can_u: Sequence[int] | np.ndarray | None = None,
        can_v: Sequence[int] | np.ndarray | None = None,
        can_weight: Sequence[float] | np.ndarray | None = None,
        # Term (4a): Quality-adaptive ARAP + regular-polygon blend
        w_rigid: float = 0.0,
        reg_blend: Sequence[float] | np.ndarray | None = None,
        face_target_area: Sequence[float] | np.ndarray | None = None,
        # Term (4b): Parameterized soft fairness barrier
        w_guard: float = 0.0,
        w_flip_mult: float = 10.0,
        min_edge_len: float = 0.0,
        face_area_min: Sequence[float] | np.ndarray | None = None,
        face_area_max: Sequence[float] | np.ndarray | None = None,
        prox_a: Sequence[int] | np.ndarray | None = None,
        prox_b: Sequence[int] | np.ndarray | None = None,
        min_vertex_dist: float = 0.0,
        # Term (5): Fixed canvas box barrier D_pad
        w_box: float = 0.0,
        box_bounds: tuple[float, float, float, float] | None = None,
        # Term (6): Unfolding freedom anchor
        w_anc: float = 0.0,
        return_grad: bool = True,
    ) -> tuple[float, np.ndarray | None, dict[str, float]]:
        """Evaluate total energy, exact analytic gradient, and per-term breakdown."""
        if not self._handle:
            raise RuntimeError("CoUnfoldKernel handle has been closed.")

        xy_arr = np.ascontiguousarray(xy, dtype=np.float64)
        orig_shape = xy_arr.shape
        xy_flat = xy_arr.ravel()
        if len(xy_flat) != 2 * self.n_nodes:
            raise ValueError(f"Expected {2 * self.n_nodes} coordinates, got {len(xy_flat)}.")

        # Term (1)
        pa_arr, pa_ptr = _as_optional_i32(pair_a)
        pair_count = 0 if pa_arr is None else int(len(pa_arr))
        pb_arr, pb_ptr = _as_optional_i32(pair_b, pair_count if pair_count else None)
        pw_arr, pw_ptr = _as_optional_f64(pair_weight, pair_count if pair_count else None)
        pm_arr, pm_ptr = _as_optional_f64(pair_margin, pair_count if pair_count else None)

        # Term (2)
        fp_arr, fp_ptr = _as_optional_f64(face_pressure, self.n_faces)
        ft_arr, ft_ptr = _as_optional_f64(face_target_xy, 2 * self.n_faces)
        ht_arr, ht_ptr = _as_optional_u8(has_target, self.n_faces)
        if rho_grid is not None:
            rg_2d = np.ascontiguousarray(rho_grid, dtype=np.float64)
            if rg_2d.ndim != 2 or rg_2d.shape[0] != rg_2d.shape[1] or rg_2d.shape[0] < 2:
                raise ValueError(f"rho_grid must be square (G, G) with G >= 2, got {rg_2d.shape}.")
            grid_res = int(rg_2d.shape[0])
            rg_arr = rg_2d.ravel()
            rg_ptr = rg_arr.ctypes.data_as(DoublePointer)
            if grid_bounds is None:
                raise ValueError("grid_bounds=(xmin, xmax, ymin, ymax) is required when rho_grid is set.")
            gxmin, gxmax, gymin, gymax = (float(v) for v in grid_bounds)
        else:
            grid_res = 0
            rg_arr = None
            rg_ptr = DoublePointer()
            gxmin = gxmax = gymin = gymax = 0.0

        # Term (3)
        fz_arr, fz_ptr = _as_optional_f64(face_z, self.n_faces)
        cu_arr, cu_ptr = _as_optional_i32(can_u)
        can_count = 0 if cu_arr is None else int(len(cu_arr))
        cv_arr, cv_ptr = _as_optional_i32(can_v, can_count if can_count else None)
        cw_arr, cw_ptr = _as_optional_f64(can_weight, can_count if can_count else None)
        if w_can > 0.0 and can_count > 0 and fz_arr is None:
            raise ValueError("face_z is required when w_can > 0 and canopy pairs are provided.")

        # Term (4a)
        rb_arr, rb_ptr = _as_optional_f64(reg_blend, self.n_faces)
        fta_arr, fta_ptr = _as_optional_f64(face_target_area, self.n_faces)

        # Term (4b)
        fmin_arr, fmin_ptr = _as_optional_f64(face_area_min, self.n_faces)
        fmax_arr, fmax_ptr = _as_optional_f64(face_area_max, self.n_faces)
        pxa_arr, pxa_ptr = _as_optional_i32(prox_a)
        prox_count = 0 if pxa_arr is None else int(len(pxa_arr))
        pxb_arr, pxb_ptr = _as_optional_i32(prox_b, prox_count if prox_count else None)

        # Term (5)
        if box_bounds is not None:
            bxmin, bxmax, bymin, bymax = (float(v) for v in box_bounds)
        elif w_box > 0.0:
            raise ValueError("box_bounds=(xmin, xmax, ymin, ymax) is required when w_box > 0.")
        else:
            bxmin = bxmax = bymin = bymax = 0.0

        req = CoUnfoldEvalInput(
            xy_flat.ctypes.data_as(DoublePointer),
            pair_count, pa_ptr, pb_ptr, pw_ptr, pm_ptr, float(w_sep),
            float(w_void), float(w_tgt), float(w_grid),
            fp_ptr, ft_ptr, ht_ptr,
            grid_res, gxmin, gxmax, gymin, gymax, rg_ptr,
            float(w_can), float(delta_vis), float(elevation_deg), fz_ptr,
            can_count, cu_ptr, cv_ptr, cw_ptr,
            float(w_rigid), rb_ptr, fta_ptr,
            float(w_guard), float(w_flip_mult), float(min_edge_len),
            fmin_ptr, fmax_ptr, prox_count, pxa_ptr, pxb_ptr, float(min_vertex_dist),
            float(w_box), bxmin, bxmax, bymin, bymax,
            float(w_anc),
        )

        energy = c_double(0.0)
        terms = np.zeros(8, dtype=np.float64)
        grad_flat = np.empty(2 * self.n_nodes, dtype=np.float64) if return_grad else None
        grad_ptr = grad_flat.ctypes.data_as(DoublePointer) if grad_flat is not None else DoublePointer()

        # Keep all temporary numpy buffers alive across the C call.
        _keep = (
            xy_flat, pa_arr, pb_arr, pw_arr, pm_arr, fp_arr, ft_arr, ht_arr, rg_arr,
            fz_arr, cu_arr, cv_arr, cw_arr, rb_arr, fta_arr, fmin_arr, fmax_arr,
            pxa_arr, pxb_arr,
        )
        rc = self._evaluate(
            self._handle,
            byref(req),
            byref(energy),
            grad_ptr,
            terms.ctypes.data_as(DoublePointer),
        )
        del _keep
        if rc != 0:
            raise RuntimeError(f"Native co_unfold_evaluate failed with status {rc}.")

        grad_out = grad_flat.reshape(orig_shape) if grad_flat is not None else None
        terms_dict = {name: float(terms[idx]) for idx, name in enumerate(TERM_NAMES)}
        return float(energy.value), grad_out, terms_dict

    def make_lbfgs_objective(self, **eval_kwargs):
        """Return a SciPy L-BFGS-B callable f(x_flat) -> (energy, grad_flat)."""
        def _obj(x_flat: np.ndarray) -> tuple[float, np.ndarray]:
            e, g, _ = self.evaluate(x_flat, return_grad=True, **eval_kwargs)
            assert g is not None
            return e, g
        return _obj
