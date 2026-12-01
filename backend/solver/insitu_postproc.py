"""Python Wrappers for In-Situ Post-Processing & Optional CUDA Diagnostics."""

from __future__ import annotations

import ctypes
from dataclasses import dataclass
import json
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

import numpy as np

from backend.meshing.models import UnstructuredMesh
from backend.native_rust.mesh_handle import MeshHandle
from backend.solver.native_driver import (
    PatchBC,
    SolverPatchBcC,
    _extract_mesh_arrays,
    _raise_on_status,
    get_solver_dll,
)


@dataclass
class InSituFields:
    q_criterion: np.ndarray
    lambda2: np.ndarray
    wall_shear_stress: np.ndarray
    yplus: np.ndarray


def compute_insitu_fields(
    mesh: Union[UnstructuredMesh, MeshHandle],
    u_cell: np.ndarray,
    patch_bcs: Optional[Sequence[PatchBC]] = None,
    *,
    rho: float = 1.0,
    mu: float = 1e-3,
) -> InSituFields:
    """Compute Q-criterion, Cardano lambda2, 2nd-order wall shear stress, and y+ natively."""
    dll = get_solver_dll(strict_native=True)
    assert dll is not None
    arrs = _extract_mesh_arrays(mesh)
    n_cells = int(len(arrs["cell_volumes"]))
    n_faces = int(len(arrs["owner"]))

    u_arr = np.ascontiguousarray(u_cell, dtype=np.float64)
    if u_arr.shape != (n_cells, 3):
        raise ValueError(f"u_cell must have shape ({n_cells}, 3), got {u_arr.shape}")

    bcs = list(patch_bcs or [])
    n_patches = len(bcs)
    bc_arr = (SolverPatchBcC * n_patches)(*[b.to_c() for b in bcs]) if n_patches > 0 else None

    q_out = np.zeros(n_cells, dtype=np.float64)
    l2_out = np.zeros(n_cells, dtype=np.float64)
    wss_out = np.zeros((n_faces, 3), dtype=np.float64)
    yplus_out = np.zeros(n_faces, dtype=np.float64)

    rc = dll.cfd_solver_compute_insitu(
        n_cells,
        n_faces,
        arrs["owner"].ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
        arrs["neighbour"].ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
        arrs["cell_centres"].ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        arrs["cell_volumes"].ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        arrs["face_centres"].ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        arrs["face_areas"].ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        n_patches,
        bc_arr,
        u_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        float(rho),
        float(mu),
        q_out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        l2_out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        wss_out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        yplus_out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    _raise_on_status(dll, int(rc))
    return InSituFields(
        q_criterion=q_out,
        lambda2=l2_out,
        wall_shear_stress=wss_out,
        yplus=yplus_out,
    )


def trace_streamlines(
    mesh: Union[UnstructuredMesh, MeshHandle],
    u_cell: np.ndarray,
    seed_points: np.ndarray,
    patch_bcs: Optional[Sequence[PatchBC]] = None,
    *,
    seed_cells: Optional[np.ndarray] = None,
    dt_step: float = 0.01,
    max_steps: int = 256,
) -> List[np.ndarray]:
    """Trace RK4 streamlines with O(1) topological CellFaceCSR face-exit walking."""
    dll = get_solver_dll(strict_native=True)
    assert dll is not None
    arrs = _extract_mesh_arrays(mesh)
    n_cells = int(len(arrs["cell_volumes"]))
    n_faces = int(len(arrs["owner"]))

    u_arr = np.ascontiguousarray(u_cell, dtype=np.float64)
    seeds = np.ascontiguousarray(seed_points, dtype=np.float64)
    if seeds.ndim != 2 or seeds.shape[1] != 3:
        raise ValueError(f"seed_points must have shape (S, 3), got {seeds.shape}")
    n_seeds = int(seeds.shape[0])
    if n_seeds == 0:
        return []

    sc_arr = (
        np.ascontiguousarray(seed_cells, dtype=np.int64)
        if seed_cells is not None
        else np.full(n_seeds, -1, dtype=np.int64)
    )
    bcs = list(patch_bcs or [])
    n_patches = len(bcs)
    bc_arr = (SolverPatchBcC * n_patches)(*[b.to_c() for b in bcs]) if n_patches > 0 else None

    points_out = np.zeros((n_seeds, max_steps, 3), dtype=np.float64)
    counts_out = np.zeros(n_seeds, dtype=np.int32)

    rc = dll.cfd_solver_trace_streamlines(
        n_cells,
        n_faces,
        arrs["owner"].ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
        arrs["neighbour"].ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
        arrs["cell_centres"].ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        arrs["cell_volumes"].ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        arrs["face_centres"].ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        arrs["face_areas"].ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        n_patches,
        bc_arr,
        u_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        n_seeds,
        seeds.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        sc_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
        float(dt_step),
        int(max_steps),
        points_out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        counts_out.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
    )
    _raise_on_status(dll, int(rc))
    return [points_out[s, : int(counts_out[s])].copy() for s in range(n_seeds)]


def get_cuda_info() -> Dict[str, Any]:
    """Query compiled/runtime CUDA backend metadata from `cfd_solver_native`."""
    dll = get_solver_dll(strict_native=True)
    assert dll is not None
    raw = dll.cfd_solver_cuda_info_json()
    if not raw:
        return {"compiled": False, "available": False, "device_count": 0, "devices": []}
    return json.loads(raw.decode("utf-8"))


def verify_cuda_parity(n_cells: int = 1728) -> Tuple[float, float, float]:
    """Run CPU vs CUDA Mixed-Precision FP32-PCG/FP64-IR parity check; returns (max_err, cpu_ms, gpu_ms)."""
    dll = get_solver_dll(strict_native=True)
    assert dll is not None
    max_err = ctypes.c_double(0.0)
    cpu_ms = ctypes.c_double(0.0)
    gpu_ms = ctypes.c_double(0.0)
    rc = dll.cfd_solver_cuda_verify_parity(
        int(n_cells),
        ctypes.byref(max_err),
        ctypes.byref(cpu_ms),
        ctypes.byref(gpu_ms),
    )
    _raise_on_status(dll, int(rc))
    return float(max_err.value), float(cpu_ms.value), float(gpu_ms.value)
