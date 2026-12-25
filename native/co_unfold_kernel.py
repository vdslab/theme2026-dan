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
import math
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

TERM_NAMES_V2: tuple[str, ...] = (
    *TERM_NAMES,
    "goldi_stress",
    "hinge_wedge_dih_fan",
    "canopy_stagger",
)

TERM_NAMES_V3: tuple[str, ...] = (
    *TERM_NAMES_V2,
    "oblique_tilt_and_sparsity",
    "pillar_smoothness",
    "cluster_pillar_coherence",
    "oblique_3d_piercing",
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


class CoUnfoldEvalInputV2(Structure):
    _fields_ = [
        ("base", CoUnfoldEvalInput),
        # Target-scale normalization switch & baseline radius
        ("use_target_scale_norm", c_int32),
        ("r_base", c_double),
        # Term (8): Goldilocks band-tolerance distance potential psi_GL
        ("goldi_pair_count", c_int32),
        ("goldi_u", IntPointer),
        ("goldi_v", IntPointer),
        ("goldi_dlo", DoublePointer),
        ("goldi_dhi", DoublePointer),
        ("goldi_w", DoublePointer),
        ("w_goldi", c_double),
        # Term (9a): Shared-1-vertex angular wedge fan repulsion
        ("wedge_count", c_int32),
        ("wedge_v", IntPointer),
        ("wedge_fa", IntPointer),
        ("wedge_fb", IntPointer),
        ("wedge_cos_thr", DoublePointer),
        ("wedge_w", DoublePointer),
        ("w_wedge", c_double),
        # Term (9b): Shared-edge dihedral reflection energy
        ("dih_count", c_int32),
        ("dih_u", IntPointer),
        ("dih_w", IntPointer),
        ("dih_fa", IntPointer),
        ("dih_fb", IntPointer),
        ("dih_sign", DoublePointer),
        ("dih_eps_h", c_double),
        ("w_dih", c_double),
        # Term (9c): Move H2-A target angular wedge guidance E_fan
        ("fan_count", c_int32),
        ("fan_f", IntPointer),
        ("fan_v", IntPointer),
        ("fan_ex", DoublePointer),
        ("fan_ey", DoublePointer),
        ("fan_cos_tol", c_double),
        ("w_fan", c_double),
        # Term (10): 4-azimuth oblique-projection centroid staggering
        ("stag_count", c_int32),
        ("stag_u", IntPointer),
        ("stag_v", IntPointer),
        ("stag_rmin", DoublePointer),
        ("stag_sigma", c_double),
        ("w_stag", c_double),
    ]


class CoUnfoldEvalInputV3(Structure):
    _fields_ = [
        ("v2", CoUnfoldEvalInputV2),
        # Term (11): Oblique pillar Charbonnier verticality sparsity + soft/hard tilt barrier
        ("seg_count", c_int32),
        ("seg_a", IntPointer),
        ("seg_b", IntPointer),
        ("seg_dz", DoublePointer),
        ("seg_w_vert", DoublePointer),
        ("w_vert_default", c_double),
        ("eps_sparsity", c_double),
        ("tan_alpha_soft", c_double),
        ("tan_alpha_cap", c_double),
        ("w_tilt_soft", c_double),
        ("w_tilt_hard", c_double),
        # Term (12): Unequal-Z harmonic-scaled 3-point pillar smoothness
        ("smooth_count", c_int32),
        ("smooth_a", IntPointer),
        ("smooth_b", IntPointer),
        ("smooth_c", IntPointer),
        ("smooth_lam", DoublePointer),
        ("smooth_coeff", DoublePointer),
        ("w_smooth", c_double),
        # Term (13): Degree-normalized cluster parallel oblique pillar coherence
        ("coh_count", c_int32),
        ("coh_a1", IntPointer),
        ("coh_b1", IntPointer),
        ("coh_dz1", DoublePointer),
        ("coh_a2", IntPointer),
        ("coh_b2", IntPointer),
        ("coh_dz2", DoublePointer),
        ("coh_coeff", DoublePointer),
        ("w_cohere", c_double),
        # Term (14): Strict & Boundary 3D oblique pillar-face piercing avoidance
        ("pierce_count", c_int32),
        ("pierce_a", IntPointer),
        ("pierce_b", IntPointer),
        ("pierce_t", DoublePointer),
        ("pierce_face", IntPointer),
        ("pierce_margin", DoublePointer),
        ("w_pierce", c_double),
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
    cmd = [cxx, "-O3", "-DNDEBUG", "-fno-math-errno", "-ffp-contract=off", "-std=c++17", "-Wall", "-Wextra"]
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
        abi_ver = int(abi_fn())
        if abi_ver not in (1, 2, 3):
            raise RuntimeError(
                f"Unsupported co_unfold_kernel ABI version {abi_ver} in {path}."
            )
        self.abi_version = abi_ver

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

        if abi_ver >= 2:
            self._update_rings = self._lib.co_unfold_update_rings
            self._update_rings.argtypes = (c_void_p, IntPointer, DoublePointer)
            self._update_rings.restype = c_int32

            self._evaluate_v2 = self._lib.co_unfold_evaluate_v2
            self._evaluate_v2.argtypes = (
                c_void_p, POINTER(CoUnfoldEvalInputV2),
                DoublePointer, DoublePointer, DoublePointer,
            )
            self._evaluate_v2.restype = c_int32
        else:
            self._update_rings = None
            self._evaluate_v2 = None

        if abi_ver >= 3:
            self._evaluate_v3 = self._lib.co_unfold_evaluate_v3
            self._evaluate_v3.argtypes = (
                c_void_p, POINTER(CoUnfoldEvalInputV3),
                DoublePointer, DoublePointer, DoublePointer,
            )
            self._evaluate_v3.restype = c_int32
        else:
            self._evaluate_v3 = None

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
        self.total_inc = int(len(nodes_arr))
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

    def update_rings(
        self,
        new_face_nodes: Sequence[int] | np.ndarray | None,
        face_target_area: Sequence[float] | np.ndarray | None = None,
    ) -> None:
        """Update cyclic face rings and target areas in-place without reallocating context (ABI v2)."""
        if not self._handle:
            raise RuntimeError("CoUnfoldKernel handle has been closed.")
        if self._update_rings is None:
            raise RuntimeError("co_unfold_update_rings requires co_unfold_kernel ABI v2.")
        nodes_arr, nodes_ptr = _as_optional_i32(new_face_nodes, self.total_inc)
        area_arr, area_ptr = _as_optional_f64(face_target_area, self.n_faces)
        _keep = (nodes_arr, area_arr)
        rc = self._update_rings(self._handle, nodes_ptr, area_ptr)
        del _keep
        if rc != 0:
            raise RuntimeError(f"Native co_unfold_update_rings failed with status {rc}.")

    def _build_base_eval_input(
        self,
        xy: np.ndarray,
        *,
        pair_a: Sequence[int] | np.ndarray | None = None,
        pair_b: Sequence[int] | np.ndarray | None = None,
        pair_weight: Sequence[float] | np.ndarray | None = None,
        pair_margin: Sequence[float] | np.ndarray | None = None,
        w_sep: float = 1.0,
        w_void: float = 0.0,
        w_tgt: float = 1.0,
        w_grid: float = 1.0,
        face_pressure: Sequence[float] | np.ndarray | None = None,
        face_target_xy: np.ndarray | None = None,
        has_target: Sequence[int] | np.ndarray | None = None,
        rho_grid: np.ndarray | None = None,
        grid_bounds: tuple[float, float, float, float] | None = None,
        w_can: float = 0.0,
        delta_vis: float = 0.01,
        elevation_deg: float = 35.0,
        face_z: Sequence[float] | np.ndarray | None = None,
        can_u: Sequence[int] | np.ndarray | None = None,
        can_v: Sequence[int] | np.ndarray | None = None,
        can_weight: Sequence[float] | np.ndarray | None = None,
        w_rigid: float = 0.0,
        reg_blend: Sequence[float] | np.ndarray | None = None,
        face_target_area: Sequence[float] | np.ndarray | None = None,
        w_guard: float = 0.0,
        w_flip_mult: float = 10.0,
        min_edge_len: float = 0.0,
        face_area_min: Sequence[float] | np.ndarray | None = None,
        face_area_max: Sequence[float] | np.ndarray | None = None,
        prox_a: Sequence[int] | np.ndarray | None = None,
        prox_b: Sequence[int] | np.ndarray | None = None,
        min_vertex_dist: float = 0.0,
        w_box: float = 0.0,
        box_bounds: tuple[float, float, float, float] | None = None,
        w_anc: float = 0.0,
    ) -> tuple[CoUnfoldEvalInput, tuple[int, ...], tuple[Any, ...], np.ndarray | None]:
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
        keep = (
            xy_flat, pa_arr, pb_arr, pw_arr, pm_arr, fp_arr, ft_arr, ht_arr, rg_arr,
            fz_arr, cu_arr, cv_arr, cw_arr, rb_arr, fta_arr, fmin_arr, fmax_arr,
            pxa_arr, pxb_arr,
        )
        return req, orig_shape, keep, fz_arr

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
        """Evaluate total energy, exact analytic gradient, and per-term breakdown (ABI v1, 8 terms)."""
        if not self._handle:
            raise RuntimeError("CoUnfoldKernel handle has been closed.")

        req, orig_shape, _keep, _ = self._build_base_eval_input(
            xy,
            pair_a=pair_a, pair_b=pair_b, pair_weight=pair_weight, pair_margin=pair_margin,
            w_sep=w_sep, w_void=w_void, w_tgt=w_tgt, w_grid=w_grid,
            face_pressure=face_pressure, face_target_xy=face_target_xy, has_target=has_target,
            rho_grid=rho_grid, grid_bounds=grid_bounds,
            w_can=w_can, delta_vis=delta_vis, elevation_deg=elevation_deg, face_z=face_z,
            can_u=can_u, can_v=can_v, can_weight=can_weight,
            w_rigid=w_rigid, reg_blend=reg_blend, face_target_area=face_target_area,
            w_guard=w_guard, w_flip_mult=w_flip_mult, min_edge_len=min_edge_len,
            face_area_min=face_area_min, face_area_max=face_area_max,
            prox_a=prox_a, prox_b=prox_b, min_vertex_dist=min_vertex_dist,
            w_box=w_box, box_bounds=box_bounds, w_anc=w_anc,
        )

        energy = c_double(0.0)
        terms = np.zeros(8, dtype=np.float64)
        grad_flat = np.empty(2 * self.n_nodes, dtype=np.float64) if return_grad else None
        grad_ptr = grad_flat.ctypes.data_as(DoublePointer) if grad_flat is not None else DoublePointer()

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

    def _build_v2_eval_input(
        self,
        xy: np.ndarray,
        *,
        # ABI v1 base terms (0..7)
        pair_a: Sequence[int] | np.ndarray | None = None,
        pair_b: Sequence[int] | np.ndarray | None = None,
        pair_weight: Sequence[float] | np.ndarray | None = None,
        pair_margin: Sequence[float] | np.ndarray | None = None,
        w_sep: float = 1.0,
        w_void: float = 0.0,
        w_tgt: float = 1.0,
        w_grid: float = 1.0,
        face_pressure: Sequence[float] | np.ndarray | None = None,
        face_target_xy: np.ndarray | None = None,
        has_target: Sequence[int] | np.ndarray | None = None,
        rho_grid: np.ndarray | None = None,
        grid_bounds: tuple[float, float, float, float] | None = None,
        w_can: float = 0.0,
        delta_vis: float = 0.01,
        elevation_deg: float = 35.0,
        face_z: Sequence[float] | np.ndarray | None = None,
        can_u: Sequence[int] | np.ndarray | None = None,
        can_v: Sequence[int] | np.ndarray | None = None,
        can_weight: Sequence[float] | np.ndarray | None = None,
        w_rigid: float = 0.0,
        reg_blend: Sequence[float] | np.ndarray | None = None,
        face_target_area: Sequence[float] | np.ndarray | None = None,
        w_guard: float = 0.0,
        w_flip_mult: float = 10.0,
        min_edge_len: float = 0.0,
        face_area_min: Sequence[float] | np.ndarray | None = None,
        face_area_max: Sequence[float] | np.ndarray | None = None,
        prox_a: Sequence[int] | np.ndarray | None = None,
        prox_b: Sequence[int] | np.ndarray | None = None,
        min_vertex_dist: float = 0.0,
        w_box: float = 0.0,
        box_bounds: tuple[float, float, float, float] | None = None,
        w_anc: float = 0.0,
        # ABI v2 scale normalization
        use_target_scale_norm: bool = False,
        r_base: float | None = None,
        # Term (8)
        goldi_u: Sequence[int] | np.ndarray | None = None,
        goldi_v: Sequence[int] | np.ndarray | None = None,
        goldi_dlo: Sequence[float] | np.ndarray | None = None,
        goldi_dhi: Sequence[float] | np.ndarray | None = None,
        goldi_w: Sequence[float] | np.ndarray | None = None,
        w_goldi: float = 0.0,
        # Term (9a)
        wedge_v: Sequence[int] | np.ndarray | None = None,
        wedge_fa: Sequence[int] | np.ndarray | None = None,
        wedge_fb: Sequence[int] | np.ndarray | None = None,
        wedge_cos_thr: Sequence[float] | np.ndarray | None = None,
        wedge_w: Sequence[float] | np.ndarray | None = None,
        w_wedge: float = 0.0,
        # Term (9b)
        dih_u: Sequence[int] | np.ndarray | None = None,
        dih_w: Sequence[int] | np.ndarray | None = None,
        dih_fa: Sequence[int] | np.ndarray | None = None,
        dih_fb: Sequence[int] | np.ndarray | None = None,
        dih_sign: Sequence[float] | np.ndarray | None = None,
        dih_eps_h: float = 0.25,
        w_dih: float = 0.0,
        # Term (9c)
        fan_f: Sequence[int] | np.ndarray | None = None,
        fan_v: Sequence[int] | np.ndarray | None = None,
        fan_ex: Sequence[float] | np.ndarray | None = None,
        fan_ey: Sequence[float] | np.ndarray | None = None,
        fan_cos_tol: float = math.cos(0.175),
        w_fan: float = 0.0,
        # Term (10)
        stag_u: Sequence[int] | np.ndarray | None = None,
        stag_v: Sequence[int] | np.ndarray | None = None,
        stag_rmin: Sequence[float] | np.ndarray | None = None,
        stag_sigma: float = 0.45,
        w_stag: float = 0.0,
    ) -> tuple[CoUnfoldEvalInputV2, tuple[int, ...], tuple[Any, ...]]:
        base_req, orig_shape, keep_base, fz_arr = self._build_base_eval_input(
            xy,
            pair_a=pair_a, pair_b=pair_b, pair_weight=pair_weight, pair_margin=pair_margin,
            w_sep=w_sep, w_void=w_void, w_tgt=w_tgt, w_grid=w_grid,
            face_pressure=face_pressure, face_target_xy=face_target_xy, has_target=has_target,
            rho_grid=rho_grid, grid_bounds=grid_bounds,
            w_can=w_can, delta_vis=delta_vis, elevation_deg=elevation_deg, face_z=face_z,
            can_u=can_u, can_v=can_v, can_weight=can_weight,
            w_rigid=w_rigid, reg_blend=reg_blend, face_target_area=face_target_area,
            w_guard=w_guard, w_flip_mult=w_flip_mult, min_edge_len=min_edge_len,
            face_area_min=face_area_min, face_area_max=face_area_max,
            prox_a=prox_a, prox_b=prox_b, min_vertex_dist=min_vertex_dist,
            w_box=w_box, box_bounds=box_bounds, w_anc=w_anc,
        )

        # Term (8)
        gu_arr, gu_ptr = _as_optional_i32(goldi_u)
        goldi_count = 0 if gu_arr is None else int(len(gu_arr))
        gv_arr, gv_ptr = _as_optional_i32(goldi_v, goldi_count if goldi_count else None)
        gdlo_arr, gdlo_ptr = _as_optional_f64(goldi_dlo, goldi_count if goldi_count else None)
        gdhi_arr, gdhi_ptr = _as_optional_f64(goldi_dhi, goldi_count if goldi_count else None)
        gw_arr, gw_ptr = _as_optional_f64(goldi_w, goldi_count if goldi_count else None)

        # Term (9a)
        wv_arr, wv_ptr = _as_optional_i32(wedge_v)
        wedge_count = 0 if wv_arr is None else int(len(wv_arr))
        wfa_arr, wfa_ptr = _as_optional_i32(wedge_fa, wedge_count if wedge_count else None)
        wfb_arr, wfb_ptr = _as_optional_i32(wedge_fb, wedge_count if wedge_count else None)
        wct_arr, wct_ptr = _as_optional_f64(wedge_cos_thr, wedge_count if wedge_count else None)
        ww_arr, ww_ptr = _as_optional_f64(wedge_w, wedge_count if wedge_count else None)

        # Term (9b)
        du_arr, du_ptr = _as_optional_i32(dih_u)
        dih_count = 0 if du_arr is None else int(len(du_arr))
        dw_arr, dw_ptr = _as_optional_i32(dih_w, dih_count if dih_count else None)
        dfa_arr, dfa_ptr = _as_optional_i32(dih_fa, dih_count if dih_count else None)
        dfb_arr, dfb_ptr = _as_optional_i32(dih_fb, dih_count if dih_count else None)
        ds_arr, ds_ptr = _as_optional_f64(dih_sign, dih_count if dih_count else None)

        # Term (9c)
        ff_arr, ff_ptr = _as_optional_i32(fan_f)
        fan_count = 0 if ff_arr is None else int(len(ff_arr))
        fv_arr, fv_ptr = _as_optional_i32(fan_v, fan_count if fan_count else None)
        fex_arr, fex_ptr = _as_optional_f64(fan_ex, fan_count if fan_count else None)
        fey_arr, fey_ptr = _as_optional_f64(fan_ey, fan_count if fan_count else None)

        # Term (10)
        su_arr, su_ptr = _as_optional_i32(stag_u)
        stag_count = 0 if su_arr is None else int(len(su_arr))
        sv_arr, sv_ptr = _as_optional_i32(stag_v, stag_count if stag_count else None)
        sr_arr, sr_ptr = _as_optional_f64(stag_rmin, stag_count if stag_count else None)
        if w_stag > 0.0 and stag_count > 0 and fz_arr is None:
            raise ValueError("face_z is required when w_stag > 0 and stagger pairs are provided.")

        req_v2 = CoUnfoldEvalInputV2(
            base_req,
            1 if use_target_scale_norm else 0,
            float(r_base) if r_base is not None else 0.0,
            goldi_count, gu_ptr, gv_ptr, gdlo_ptr, gdhi_ptr, gw_ptr, float(w_goldi),
            wedge_count, wv_ptr, wfa_ptr, wfb_ptr, wct_ptr, ww_ptr, float(w_wedge),
            dih_count, du_ptr, dw_ptr, dfa_ptr, dfb_ptr, ds_ptr, float(dih_eps_h), float(w_dih),
            fan_count, ff_ptr, fv_ptr, fex_ptr, fey_ptr, float(fan_cos_tol), float(w_fan),
            stag_count, su_ptr, sv_ptr, sr_ptr, float(stag_sigma), float(w_stag),
        )
        keep_v2 = (
            keep_base,
            gu_arr, gv_arr, gdlo_arr, gdhi_arr, gw_arr,
            wv_arr, wfa_arr, wfb_arr, wct_arr, ww_arr,
            du_arr, dw_arr, dfa_arr, dfb_arr, ds_arr,
            ff_arr, fv_arr, fex_arr, fey_arr,
            su_arr, sv_arr, sr_arr,
        )
        return req_v2, orig_shape, keep_v2

    def evaluate_v2(
        self,
        xy: np.ndarray,
        *,
        # ABI v1 base terms (0..7)
        pair_a: Sequence[int] | np.ndarray | None = None,
        pair_b: Sequence[int] | np.ndarray | None = None,
        pair_weight: Sequence[float] | np.ndarray | None = None,
        pair_margin: Sequence[float] | np.ndarray | None = None,
        w_sep: float = 1.0,
        w_void: float = 0.0,
        w_tgt: float = 1.0,
        w_grid: float = 1.0,
        face_pressure: Sequence[float] | np.ndarray | None = None,
        face_target_xy: np.ndarray | None = None,
        has_target: Sequence[int] | np.ndarray | None = None,
        rho_grid: np.ndarray | None = None,
        grid_bounds: tuple[float, float, float, float] | None = None,
        w_can: float = 0.0,
        delta_vis: float = 0.01,
        elevation_deg: float = 35.0,
        face_z: Sequence[float] | np.ndarray | None = None,
        can_u: Sequence[int] | np.ndarray | None = None,
        can_v: Sequence[int] | np.ndarray | None = None,
        can_weight: Sequence[float] | np.ndarray | None = None,
        w_rigid: float = 0.0,
        reg_blend: Sequence[float] | np.ndarray | None = None,
        face_target_area: Sequence[float] | np.ndarray | None = None,
        w_guard: float = 0.0,
        w_flip_mult: float = 10.0,
        min_edge_len: float = 0.0,
        face_area_min: Sequence[float] | np.ndarray | None = None,
        face_area_max: Sequence[float] | np.ndarray | None = None,
        prox_a: Sequence[int] | np.ndarray | None = None,
        prox_b: Sequence[int] | np.ndarray | None = None,
        min_vertex_dist: float = 0.0,
        w_box: float = 0.0,
        box_bounds: tuple[float, float, float, float] | None = None,
        w_anc: float = 0.0,
        # ABI v2 scale normalization
        use_target_scale_norm: bool = False,
        r_base: float | None = None,
        # Term (8): Goldilocks band-tolerance distance potential psi_GL
        goldi_u: Sequence[int] | np.ndarray | None = None,
        goldi_v: Sequence[int] | np.ndarray | None = None,
        goldi_dlo: Sequence[float] | np.ndarray | None = None,
        goldi_dhi: Sequence[float] | np.ndarray | None = None,
        goldi_w: Sequence[float] | np.ndarray | None = None,
        w_goldi: float = 0.0,
        # Term (9a): Shared-1-vertex angular wedge fan repulsion
        wedge_v: Sequence[int] | np.ndarray | None = None,
        wedge_fa: Sequence[int] | np.ndarray | None = None,
        wedge_fb: Sequence[int] | np.ndarray | None = None,
        wedge_cos_thr: Sequence[float] | np.ndarray | None = None,
        wedge_w: Sequence[float] | np.ndarray | None = None,
        w_wedge: float = 0.0,
        # Term (9b): Shared-edge dihedral reflection energy
        dih_u: Sequence[int] | np.ndarray | None = None,
        dih_w: Sequence[int] | np.ndarray | None = None,
        dih_fa: Sequence[int] | np.ndarray | None = None,
        dih_fb: Sequence[int] | np.ndarray | None = None,
        dih_sign: Sequence[float] | np.ndarray | None = None,
        dih_eps_h: float = 0.25,
        w_dih: float = 0.0,
        # Term (9c): Move H2-A target angular wedge guidance E_fan
        fan_f: Sequence[int] | np.ndarray | None = None,
        fan_v: Sequence[int] | np.ndarray | None = None,
        fan_ex: Sequence[float] | np.ndarray | None = None,
        fan_ey: Sequence[float] | np.ndarray | None = None,
        fan_cos_tol: float = math.cos(0.175),
        w_fan: float = 0.0,
        # Term (10): 4-azimuth oblique-projection centroid staggering
        stag_u: Sequence[int] | np.ndarray | None = None,
        stag_v: Sequence[int] | np.ndarray | None = None,
        stag_rmin: Sequence[float] | np.ndarray | None = None,
        stag_sigma: float = 0.45,
        w_stag: float = 0.0,
        return_grad: bool = True,
    ) -> tuple[float, np.ndarray | None, dict[str, float]]:
        """Evaluate extended 11-term Goldilocks energy and exact analytic gradient (ABI v2)."""
        if not self._handle:
            raise RuntimeError("CoUnfoldKernel handle has been closed.")
        if self._evaluate_v2 is None:
            raise RuntimeError("co_unfold_evaluate_v2 requires co_unfold_kernel ABI v2.")

        req_v2, orig_shape, _keep = self._build_v2_eval_input(
            xy,
            pair_a=pair_a, pair_b=pair_b, pair_weight=pair_weight, pair_margin=pair_margin,
            w_sep=w_sep, w_void=w_void, w_tgt=w_tgt, w_grid=w_grid,
            face_pressure=face_pressure, face_target_xy=face_target_xy, has_target=has_target,
            rho_grid=rho_grid, grid_bounds=grid_bounds,
            w_can=w_can, delta_vis=delta_vis, elevation_deg=elevation_deg, face_z=face_z,
            can_u=can_u, can_v=can_v, can_weight=can_weight,
            w_rigid=w_rigid, reg_blend=reg_blend, face_target_area=face_target_area,
            w_guard=w_guard, w_flip_mult=w_flip_mult, min_edge_len=min_edge_len,
            face_area_min=face_area_min, face_area_max=face_area_max,
            prox_a=prox_a, prox_b=prox_b, min_vertex_dist=min_vertex_dist,
            w_box=w_box, box_bounds=box_bounds, w_anc=w_anc,
            use_target_scale_norm=use_target_scale_norm, r_base=r_base,
            goldi_u=goldi_u, goldi_v=goldi_v, goldi_dlo=goldi_dlo, goldi_dhi=goldi_dhi,
            goldi_w=goldi_w, w_goldi=w_goldi,
            wedge_v=wedge_v, wedge_fa=wedge_fa, wedge_fb=wedge_fb,
            wedge_cos_thr=wedge_cos_thr, wedge_w=wedge_w, w_wedge=w_wedge,
            dih_u=dih_u, dih_w=dih_w, dih_fa=dih_fa, dih_fb=dih_fb,
            dih_sign=dih_sign, dih_eps_h=dih_eps_h, w_dih=w_dih,
            fan_f=fan_f, fan_v=fan_v, fan_ex=fan_ex, fan_ey=fan_ey,
            fan_cos_tol=fan_cos_tol, w_fan=w_fan,
            stag_u=stag_u, stag_v=stag_v, stag_rmin=stag_rmin,
            stag_sigma=stag_sigma, w_stag=w_stag,
        )

        energy = c_double(0.0)
        terms = np.zeros(11, dtype=np.float64)
        grad_flat = np.empty(2 * self.n_nodes, dtype=np.float64) if return_grad else None
        grad_ptr = grad_flat.ctypes.data_as(DoublePointer) if grad_flat is not None else DoublePointer()

        rc = self._evaluate_v2(
            self._handle,
            byref(req_v2),
            byref(energy),
            grad_ptr,
            terms.ctypes.data_as(DoublePointer),
        )
        del _keep
        if rc != 0:
            raise RuntimeError(f"Native co_unfold_evaluate_v2 failed with status {rc}.")

        grad_out = grad_flat.reshape(orig_shape) if grad_flat is not None else None
        terms_dict = {name: float(terms[idx]) for idx, name in enumerate(TERM_NAMES_V2)}
        return float(energy.value), grad_out, terms_dict

    def evaluate_v3(
        self,
        xy: np.ndarray,
        *,
        # ABI v1 base terms (0..7)
        pair_a: Sequence[int] | np.ndarray | None = None,
        pair_b: Sequence[int] | np.ndarray | None = None,
        pair_weight: Sequence[float] | np.ndarray | None = None,
        pair_margin: Sequence[float] | np.ndarray | None = None,
        w_sep: float = 1.0,
        w_void: float = 0.0,
        w_tgt: float = 1.0,
        w_grid: float = 1.0,
        face_pressure: Sequence[float] | np.ndarray | None = None,
        face_target_xy: np.ndarray | None = None,
        has_target: Sequence[int] | np.ndarray | None = None,
        rho_grid: np.ndarray | None = None,
        grid_bounds: tuple[float, float, float, float] | None = None,
        w_can: float = 0.0,
        delta_vis: float = 0.01,
        elevation_deg: float = 35.0,
        face_z: Sequence[float] | np.ndarray | None = None,
        can_u: Sequence[int] | np.ndarray | None = None,
        can_v: Sequence[int] | np.ndarray | None = None,
        can_weight: Sequence[float] | np.ndarray | None = None,
        w_rigid: float = 0.0,
        reg_blend: Sequence[float] | np.ndarray | None = None,
        face_target_area: Sequence[float] | np.ndarray | None = None,
        w_guard: float = 0.0,
        w_flip_mult: float = 10.0,
        min_edge_len: float = 0.0,
        face_area_min: Sequence[float] | np.ndarray | None = None,
        face_area_max: Sequence[float] | np.ndarray | None = None,
        prox_a: Sequence[int] | np.ndarray | None = None,
        prox_b: Sequence[int] | np.ndarray | None = None,
        min_vertex_dist: float = 0.0,
        w_box: float = 0.0,
        box_bounds: tuple[float, float, float, float] | None = None,
        w_anc: float = 0.0,
        # ABI v2 scale normalization + terms (8..10)
        use_target_scale_norm: bool = False,
        r_base: float | None = None,
        goldi_u: Sequence[int] | np.ndarray | None = None,
        goldi_v: Sequence[int] | np.ndarray | None = None,
        goldi_dlo: Sequence[float] | np.ndarray | None = None,
        goldi_dhi: Sequence[float] | np.ndarray | None = None,
        goldi_w: Sequence[float] | np.ndarray | None = None,
        w_goldi: float = 0.0,
        wedge_v: Sequence[int] | np.ndarray | None = None,
        wedge_fa: Sequence[int] | np.ndarray | None = None,
        wedge_fb: Sequence[int] | np.ndarray | None = None,
        wedge_cos_thr: Sequence[float] | np.ndarray | None = None,
        wedge_w: Sequence[float] | np.ndarray | None = None,
        w_wedge: float = 0.0,
        dih_u: Sequence[int] | np.ndarray | None = None,
        dih_w: Sequence[int] | np.ndarray | None = None,
        dih_fa: Sequence[int] | np.ndarray | None = None,
        dih_fb: Sequence[int] | np.ndarray | None = None,
        dih_sign: Sequence[float] | np.ndarray | None = None,
        dih_eps_h: float = 0.25,
        w_dih: float = 0.0,
        fan_f: Sequence[int] | np.ndarray | None = None,
        fan_v: Sequence[int] | np.ndarray | None = None,
        fan_ex: Sequence[float] | np.ndarray | None = None,
        fan_ey: Sequence[float] | np.ndarray | None = None,
        fan_cos_tol: float = math.cos(0.175),
        w_fan: float = 0.0,
        stag_u: Sequence[int] | np.ndarray | None = None,
        stag_v: Sequence[int] | np.ndarray | None = None,
        stag_rmin: Sequence[float] | np.ndarray | None = None,
        stag_sigma: float = 0.45,
        w_stag: float = 0.0,
        # Term (11): Oblique tilt & verticality sparsity
        seg_a: Sequence[int] | np.ndarray | None = None,
        seg_b: Sequence[int] | np.ndarray | None = None,
        seg_dz: Sequence[float] | np.ndarray | None = None,
        seg_w_vert: Sequence[float] | np.ndarray | None = None,
        w_vert_default: float = 0.0,
        eps_sparsity: float = 0.0,
        tan_alpha_soft: float = math.tan(math.radians(22.0)),
        tan_alpha_cap: float = math.tan(math.radians(35.0)),
        w_tilt_soft: float = 0.0,
        w_tilt_hard: float = 0.0,
        # Term (12): Unequal-Z 3-point pillar smoothness
        smooth_a: Sequence[int] | np.ndarray | None = None,
        smooth_b: Sequence[int] | np.ndarray | None = None,
        smooth_c: Sequence[int] | np.ndarray | None = None,
        smooth_lam: Sequence[float] | np.ndarray | None = None,
        smooth_coeff: Sequence[float] | np.ndarray | None = None,
        w_smooth: float = 0.0,
        # Term (13): Cluster parallel oblique pillar coherence
        coh_a1: Sequence[int] | np.ndarray | None = None,
        coh_b1: Sequence[int] | np.ndarray | None = None,
        coh_dz1: Sequence[float] | np.ndarray | None = None,
        coh_a2: Sequence[int] | np.ndarray | None = None,
        coh_b2: Sequence[int] | np.ndarray | None = None,
        coh_dz2: Sequence[float] | np.ndarray | None = None,
        coh_coeff: Sequence[float] | np.ndarray | None = None,
        w_cohere: float = 0.0,
        # Term (14): Strict & Boundary 3D oblique pillar-face piercing avoidance
        pierce_a: Sequence[int] | np.ndarray | None = None,
        pierce_b: Sequence[int] | np.ndarray | None = None,
        pierce_t: Sequence[float] | np.ndarray | None = None,
        pierce_face: Sequence[int] | np.ndarray | None = None,
        pierce_margin: Sequence[float] | np.ndarray | None = None,
        w_pierce: float = 0.0,
        return_grad: bool = True,
    ) -> tuple[float, np.ndarray | None, dict[str, float]]:
        """Evaluate extended 15-term Selective Oblique-Pillar energy and exact analytic gradient (ABI v3)."""
        if not self._handle:
            raise RuntimeError("CoUnfoldKernel handle has been closed.")
        if self._evaluate_v3 is None:
            raise RuntimeError("co_unfold_evaluate_v3 requires co_unfold_kernel ABI v3.")

        req_v2, orig_shape, keep_v2 = self._build_v2_eval_input(
            xy,
            pair_a=pair_a, pair_b=pair_b, pair_weight=pair_weight, pair_margin=pair_margin,
            w_sep=w_sep, w_void=w_void, w_tgt=w_tgt, w_grid=w_grid,
            face_pressure=face_pressure, face_target_xy=face_target_xy, has_target=has_target,
            rho_grid=rho_grid, grid_bounds=grid_bounds,
            w_can=w_can, delta_vis=delta_vis, elevation_deg=elevation_deg, face_z=face_z,
            can_u=can_u, can_v=can_v, can_weight=can_weight,
            w_rigid=w_rigid, reg_blend=reg_blend, face_target_area=face_target_area,
            w_guard=w_guard, w_flip_mult=w_flip_mult, min_edge_len=min_edge_len,
            face_area_min=face_area_min, face_area_max=face_area_max,
            prox_a=prox_a, prox_b=prox_b, min_vertex_dist=min_vertex_dist,
            w_box=w_box, box_bounds=box_bounds, w_anc=w_anc,
            use_target_scale_norm=use_target_scale_norm, r_base=r_base,
            goldi_u=goldi_u, goldi_v=goldi_v, goldi_dlo=goldi_dlo, goldi_dhi=goldi_dhi,
            goldi_w=goldi_w, w_goldi=w_goldi,
            wedge_v=wedge_v, wedge_fa=wedge_fa, wedge_fb=wedge_fb,
            wedge_cos_thr=wedge_cos_thr, wedge_w=wedge_w, w_wedge=w_wedge,
            dih_u=dih_u, dih_w=dih_w, dih_fa=dih_fa, dih_fb=dih_fb,
            dih_sign=dih_sign, dih_eps_h=dih_eps_h, w_dih=w_dih,
            fan_f=fan_f, fan_v=fan_v, fan_ex=fan_ex, fan_ey=fan_ey,
            fan_cos_tol=fan_cos_tol, w_fan=w_fan,
            stag_u=stag_u, stag_v=stag_v, stag_rmin=stag_rmin,
            stag_sigma=stag_sigma, w_stag=w_stag,
        )

        # Term (11)
        sa_arr, sa_ptr = _as_optional_i32(seg_a)
        seg_count = 0 if sa_arr is None else int(len(sa_arr))
        sb_arr, sb_ptr = _as_optional_i32(seg_b, seg_count if seg_count else None)
        sdz_arr, sdz_ptr = _as_optional_f64(seg_dz, seg_count if seg_count else None)
        swv_arr, swv_ptr = _as_optional_f64(seg_w_vert, seg_count if seg_count else None)

        # Term (12)
        sma_arr, sma_ptr = _as_optional_i32(smooth_a)
        smooth_count = 0 if sma_arr is None else int(len(sma_arr))
        smb_arr, smb_ptr = _as_optional_i32(smooth_b, smooth_count if smooth_count else None)
        smc_arr, smc_ptr = _as_optional_i32(smooth_c, smooth_count if smooth_count else None)
        sml_arr, sml_ptr = _as_optional_f64(smooth_lam, smooth_count if smooth_count else None)
        smk_arr, smk_ptr = _as_optional_f64(smooth_coeff, smooth_count if smooth_count else None)

        # Term (13)
        ca1_arr, ca1_ptr = _as_optional_i32(coh_a1)
        coh_count = 0 if ca1_arr is None else int(len(ca1_arr))
        cb1_arr, cb1_ptr = _as_optional_i32(coh_b1, coh_count if coh_count else None)
        cdz1_arr, cdz1_ptr = _as_optional_f64(coh_dz1, coh_count if coh_count else None)
        ca2_arr, ca2_ptr = _as_optional_i32(coh_a2, coh_count if coh_count else None)
        cb2_arr, cb2_ptr = _as_optional_i32(coh_b2, coh_count if coh_count else None)
        cdz2_arr, cdz2_ptr = _as_optional_f64(coh_dz2, coh_count if coh_count else None)
        ck_arr, ck_ptr = _as_optional_f64(coh_coeff, coh_count if coh_count else None)

        # Term (14)
        pa3_arr, pa3_ptr = _as_optional_i32(pierce_a)
        pierce_count = 0 if pa3_arr is None else int(len(pa3_arr))
        pb3_arr, pb3_ptr = _as_optional_i32(pierce_b, pierce_count if pierce_count else None)
        pt3_arr, pt3_ptr = _as_optional_f64(pierce_t, pierce_count if pierce_count else None)
        pf3_arr, pf3_ptr = _as_optional_i32(pierce_face, pierce_count if pierce_count else None)
        pm3_arr, pm3_ptr = _as_optional_f64(pierce_margin, pierce_count if pierce_count else None)

        req_v3 = CoUnfoldEvalInputV3(
            req_v2,
            seg_count, sa_ptr, sb_ptr, sdz_ptr, swv_ptr,
            float(w_vert_default), float(eps_sparsity),
            float(tan_alpha_soft), float(tan_alpha_cap),
            float(w_tilt_soft), float(w_tilt_hard),
            smooth_count, sma_ptr, smb_ptr, smc_ptr, sml_ptr, smk_ptr, float(w_smooth),
            coh_count, ca1_ptr, cb1_ptr, cdz1_ptr, ca2_ptr, cb2_ptr, cdz2_ptr, ck_ptr, float(w_cohere),
            pierce_count, pa3_ptr, pb3_ptr, pt3_ptr, pf3_ptr, pm3_ptr, float(w_pierce),
        )

        energy = c_double(0.0)
        terms = np.zeros(15, dtype=np.float64)
        grad_flat = np.empty(2 * self.n_nodes, dtype=np.float64) if return_grad else None
        grad_ptr = grad_flat.ctypes.data_as(DoublePointer) if grad_flat is not None else DoublePointer()

        _keep = (
            keep_v2,
            sa_arr, sb_arr, sdz_arr, swv_arr,
            sma_arr, smb_arr, smc_arr, sml_arr, smk_arr,
            ca1_arr, cb1_arr, cdz1_arr, ca2_arr, cb2_arr, cdz2_arr, ck_arr,
            pa3_arr, pb3_arr, pt3_arr, pf3_arr, pm3_arr,
        )
        rc = self._evaluate_v3(
            self._handle,
            byref(req_v3),
            byref(energy),
            grad_ptr,
            terms.ctypes.data_as(DoublePointer),
        )
        del _keep
        if rc != 0:
            raise RuntimeError(f"Native co_unfold_evaluate_v3 failed with status {rc}.")

        grad_out = grad_flat.reshape(orig_shape) if grad_flat is not None else None
        terms_dict = {name: float(terms[idx]) for idx, name in enumerate(TERM_NAMES_V3)}
        return float(energy.value), grad_out, terms_dict

    def make_lbfgs_objective(self, **eval_kwargs):
        """Return a SciPy L-BFGS-B callable f(x_flat) -> (energy, grad_flat) using ABI v1."""
        def _obj(x_flat: np.ndarray) -> tuple[float, np.ndarray]:
            e, g, _ = self.evaluate(x_flat, return_grad=True, **eval_kwargs)
            assert g is not None
            return e, g
        return _obj

    def make_lbfgs_objective_v2(self, **eval_kwargs):
        """Return a SciPy L-BFGS-B callable f(x_flat) -> (energy, grad_flat) using ABI v2."""
        def _obj(x_flat: np.ndarray) -> tuple[float, np.ndarray]:
            e, g, _ = self.evaluate_v2(x_flat, return_grad=True, **eval_kwargs)
            assert g is not None
            return e, g
        return _obj

    def make_lbfgs_objective_v3(self, **eval_kwargs):
        """Return a SciPy L-BFGS-B callable f(x_flat) -> (energy, grad_flat) using ABI v3."""
        def _obj(x_flat: np.ndarray) -> tuple[float, np.ndarray]:
            e, g, _ = self.evaluate_v3(x_flat, return_grad=True, **eval_kwargs)
            assert g is not None
            return e, g
        return _obj
