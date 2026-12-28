"""C-ABI Python Driver for the Native C++20/OpenMP 4-Quadrant FVM Solver."""

from __future__ import annotations

import ctypes
from dataclasses import dataclass, field
from enum import IntEnum
import json
import os
from pathlib import Path
import sys
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

import numpy as np

from backend.meshing.models import UnstructuredMesh
from backend.native_rust.mesh_handle import MeshHandle


class SolverCouplingMode(IntEnum):
    SIMPLE = 0
    PISO = 1
    PIMPLE = 2
    COUPLED_4X4 = 3
    COUPLED_5X5 = 4
    JFNK_COUPLED = 5


CFD_SOLVER_OK = 0
CFD_SOLVER_INVALID_ARGUMENT = -1
CFD_SOLVER_EXCEPTION_OR_OOM = -2
CFD_SOLVER_INVARIANT_VIOLATED = -20
CFD_SOLVER_DIVERGED = -25
CFD_SOLVER_ABI_MISMATCH = -30


class SolverLinearMode(IntEnum):
    AMG_IR_FGMRES = 0
    AMG_BICGSTAB = 1
    AMG_PCG = 2
    GCRO_DR = 3
    BLOCK_PCD_FGMRES = 4
    CPR_FGMRES = 5


class SolverPreconditionerMode(IntEnum):
    AUTO = 0
    BLOCK_JACOBI = 1
    PCD_SCHUR = 2
    CPR_2STAGE = 3
    SIMPLE_RIGHT = 4


class SolverPatchBcType(IntEnum):
    WALL_NOSLIP = 0
    INLET_VELOCITY = 1
    OUTLET_PRESSURE = 2
    SYMMETRY = 3
    EMPTY = 4
    MOVING_WALL = 5
    MAPPED_CHT = 6


class SolverThermalBcType(IntEnum):
    ZERO_GRADIENT = 0
    FIXED_VALUE = 1
    FIXED_FLUX = 2
    ROBIN_CHT = 3


class SolverConfigC(ctypes.Structure):
    _fields_ = [
        ("coupling_mode", ctypes.c_int32),
        ("max_iters", ctypes.c_int32),
        ("piso_correctors", ctypes.c_int32),
        ("nonorth_correctors", ctypes.c_int32),
        ("enable_energy", ctypes.c_int32),
        ("use_wls_grad", ctypes.c_int32),
        ("linear_solver", ctypes.c_int32),
        ("enable_nonorth_corr", ctypes.c_int32),
        ("dt", ctypes.c_double),
        ("alpha_u", ctypes.c_double),
        ("alpha_p", ctypes.c_double),
        ("alpha_t", ctypes.c_double),
        ("rho", ctypes.c_double),
        ("mu", ctypes.c_double),
        ("cp", ctypes.c_double),
        ("kappa", ctypes.c_double),
        ("tol_rel", ctypes.c_double),
        ("linear_tol", ctypes.c_double),
        ("anderson_m", ctypes.c_int32),
        ("gcro_dr_k", ctypes.c_int32),
        ("preconditioner_mode", ctypes.c_int32),
        ("enable_mrf", ctypes.c_int32),
        ("mrf_omega", ctypes.c_double * 3),
        ("mrf_origin", ctypes.c_double * 3),
        ("pseudo_cfl", ctypes.c_double),
        ("beta_thermal", ctypes.c_double),
        ("gravity", ctypes.c_double * 3),
        ("t_ref", ctypes.c_double),
    ]


class SolverPatchBcC(ctypes.Structure):
    _fields_ = [
        ("start_face", ctypes.c_int64),
        ("num_faces", ctypes.c_int64),
        ("bc_type", ctypes.c_int32),
        ("t_bc_type", ctypes.c_int32),
        ("u_val", ctypes.c_double * 3),
        ("p_val", ctypes.c_double),
        ("t_val", ctypes.c_double),
        ("q_val", ctypes.c_double),
        ("region_id", ctypes.c_int32),
        ("patch_id", ctypes.c_int32),
        ("name", ctypes.c_char * 32),
    ]


class SolverReportC(ctypes.Structure):
    _fields_ = [
        ("status", ctypes.c_int32),
        ("iterations", ctypes.c_int32),
        ("converged", ctypes.c_int32),
        ("pressure_solves", ctypes.c_int32),
        ("n_seg0_fast", ctypes.c_int64),
        ("n_seg1_corr", ctypes.c_int64),
        ("n_seg2_halo_fast", ctypes.c_int64),
        ("n_seg3_halo_corr", ctypes.c_int64),
        ("residual_u", ctypes.c_double),
        ("residual_p", ctypes.c_double),
        ("residual_t", ctypes.c_double),
        ("max_continuity_err", ctypes.c_double),
        ("elapsed_ms", ctypes.c_double),
        ("mass_imbalance", ctypes.c_double),
        ("linear_iters_total", ctypes.c_int32),
        ("aa_steps_accepted", ctypes.c_int32),
        ("final_cfl", ctypes.c_double),
    ]


_SOLVER_DLL: Optional[ctypes.CDLL] = None
_DLL_DIR_HANDLES: List[Any] = []


def _find_solver_library() -> Optional[Path]:
    env_path = os.environ.get("CFD_SOLVER_NATIVE_LIB_PATH")
    if env_path:
        cand = Path(env_path)
        return cand if cand.is_file() else None

    pkg_dir = Path(__file__).resolve().parent
    build_dir = pkg_dir / "native" / "build"
    if sys.platform.startswith("win"):
        names = ["cfd_solver_native.dll", "libcfd_solver_native.dll"]
    elif sys.platform == "darwin":
        names = ["libcfd_solver_native.dylib", "cfd_solver_native.dylib"]
    else:
        names = ["libcfd_solver_native.so", "cfd_solver_native.so"]

    cands: List[Path] = []
    for d in (build_dir / "Release", build_dir, pkg_dir, build_dir / "Debug"):
        for n in names:
            p = d / n
            if p.is_file():
                cands.append(p)
    if not cands:
        return None
    cands.sort(key=lambda p: p.stat().st_mtime, reverse=True)
    return cands[0]


def _verify_solver_abi(dll: ctypes.CDLL) -> None:
    dll.cfd_solver_abi_layout_json.restype = ctypes.c_char_p
    dll.cfd_solver_abi_layout_json.argtypes = []
    raw = dll.cfd_solver_abi_layout_json()
    if not raw:
        raise RuntimeError("cfd_solver_abi_layout_json() returned NULL")
    layout = json.loads(raw.decode("utf-8"))
    if int(layout.get("solver_abi_version", -1)) != 2:
        raise RuntimeError(f"Unsupported solver_abi_version={layout.get('solver_abi_version')}")

    structs = layout["structs"]
    for name, cls in (
        ("SolverConfigC", SolverConfigC),
        ("SolverPatchBcC", SolverPatchBcC),
        ("SolverReportC", SolverReportC),
    ):
        if ctypes.sizeof(cls) != int(structs[name]["size"]):
            raise RuntimeError(f"ABI size mismatch for {name}")
        for fname, exp_off in structs[name]["offsets"].items():
            if getattr(cls, fname).offset != int(exp_off):
                raise RuntimeError(f"ABI offset mismatch for {name}.{fname}")


def _bind_signatures(dll: ctypes.CDLL) -> None:
    dll.cfd_solver_last_error.restype = ctypes.c_char_p
    dll.cfd_solver_last_error.argtypes = []

    dll.cfd_solver_verify_ad_complex_step.restype = ctypes.c_int32
    dll.cfd_solver_verify_ad_complex_step.argtypes = [ctypes.POINTER(ctypes.c_double)]

    dll.cfd_solver_verify_jfnk_jvp_complex_step.restype = ctypes.c_int32
    dll.cfd_solver_verify_jfnk_jvp_complex_step.argtypes = [ctypes.POINTER(ctypes.c_double)]

    dll.cfd_solver_run_scalar_mms.restype = ctypes.c_int32
    dll.cfd_solver_run_scalar_mms.argtypes = [
        ctypes.c_int64,
        ctypes.c_int64,
        ctypes.POINTER(ctypes.c_int64),
        ctypes.POINTER(ctypes.c_int64),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.c_double,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(SolverConfigC),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(SolverReportC),
    ]

    dll.cfd_solver_run_flow.restype = ctypes.c_int32
    dll.cfd_solver_run_flow.argtypes = [
        ctypes.c_int64,
        ctypes.c_int64,
        ctypes.POINTER(ctypes.c_int64),
        ctypes.POINTER(ctypes.c_int64),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int32),
        ctypes.c_int32,
        ctypes.POINTER(SolverPatchBcC),
        ctypes.POINTER(SolverConfigC),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(SolverReportC),
    ]

    dll.cfd_solver_compute_insitu.restype = ctypes.c_int32
    dll.cfd_solver_compute_insitu.argtypes = [
        ctypes.c_int64,
        ctypes.c_int64,
        ctypes.POINTER(ctypes.c_int64),
        ctypes.POINTER(ctypes.c_int64),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.c_int32,
        ctypes.POINTER(SolverPatchBcC),
        ctypes.POINTER(ctypes.c_double),
        ctypes.c_double,
        ctypes.c_double,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
    ]

    dll.cfd_solver_trace_streamlines.restype = ctypes.c_int32
    dll.cfd_solver_trace_streamlines.argtypes = [
        ctypes.c_int64,
        ctypes.c_int64,
        ctypes.POINTER(ctypes.c_int64),
        ctypes.POINTER(ctypes.c_int64),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.c_int32,
        ctypes.POINTER(SolverPatchBcC),
        ctypes.POINTER(ctypes.c_double),
        ctypes.c_int32,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int64),
        ctypes.c_double,
        ctypes.c_int32,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int32),
    ]

    dll.cfd_solver_cuda_info_json.restype = ctypes.c_char_p
    dll.cfd_solver_cuda_info_json.argtypes = []

    dll.cfd_solver_cuda_verify_parity.restype = ctypes.c_int32
    dll.cfd_solver_cuda_verify_parity.argtypes = [
        ctypes.c_int32,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
    ]


def _register_windows_runtime_dirs(lib_path: Path) -> None:
    if not sys.platform.startswith("win") or not hasattr(os, "add_dll_directory"):
        return
    cands: List[Path] = [lib_path.parent]
    cuda_env = os.environ.get("CUDA_PATH")
    if cuda_env:
        cands.append(Path(cuda_env) / "bin")
    win_cuda = Path(r"C:\Program Files\NVIDIA GPU Computing Toolkit\CUDA")
    if win_cuda.is_dir():
        for sub in sorted(win_cuda.glob("v12.*"), reverse=True):
            cands.append(sub / "bin")
        for sub in sorted(win_cuda.glob("v13.*"), reverse=True):
            cands.append(sub / "bin")
    for d in cands:
        if d.is_dir():
            try:
                _DLL_DIR_HANDLES.append(os.add_dll_directory(str(d)))
            except OSError:
                pass


def get_solver_dll(strict_native: bool = True) -> Optional[ctypes.CDLL]:
    global _SOLVER_DLL
    if _SOLVER_DLL is not None:
        return _SOLVER_DLL
    lib_path = _find_solver_library()
    if lib_path is None:
        if strict_native:
            raise RuntimeError(
                "cfd_solver_native shared library not found. Build via: "
                ".\\.venv\\Scripts\\python.exe tools/dev.py build"
            )
        return None
    _register_windows_runtime_dirs(lib_path)
    dll = ctypes.CDLL(str(lib_path))
    _verify_solver_abi(dll)
    _bind_signatures(dll)
    _SOLVER_DLL = dll
    return dll


@dataclass
class NativeSolverConfig:
    coupling_mode: SolverCouplingMode = SolverCouplingMode.SIMPLE
    max_iters: int = 200
    piso_correctors: int = 2
    nonorth_correctors: int = 2
    enable_energy: bool = False
    use_wls_grad: bool = True
    linear_solver: SolverLinearMode = SolverLinearMode.AMG_IR_FGMRES
    enable_nonorth_corr: bool = True
    dt: float = 0.01
    alpha_u: float = 0.7
    alpha_p: float = 0.3
    alpha_t: float = 0.85
    rho: float = 1.0
    mu: float = 1e-3
    cp: float = 1005.0
    kappa: float = 0.025
    tol_rel: float = 1e-6
    linear_tol: float = 1e-10
    anderson_m: int = 0
    gcro_dr_k: int = 8
    preconditioner_mode: SolverPreconditionerMode = SolverPreconditionerMode.AUTO
    enable_mrf: bool = False
    mrf_omega: Tuple[float, float, float] = (0.0, 0.0, 0.0)
    mrf_origin: Tuple[float, float, float] = (0.0, 0.0, 0.0)
    pseudo_cfl: float = 50.0
    beta_thermal: float = 0.0
    gravity: Tuple[float, float, float] = (0.0, 0.0, 0.0)
    t_ref: float = 300.0

    def to_c(self) -> SolverConfigC:
        c = SolverConfigC(
            coupling_mode=int(self.coupling_mode),
            max_iters=int(self.max_iters),
            piso_correctors=int(self.piso_correctors),
            nonorth_correctors=int(self.nonorth_correctors),
            enable_energy=1 if self.enable_energy else 0,
            use_wls_grad=1 if self.use_wls_grad else 0,
            linear_solver=int(self.linear_solver),
            enable_nonorth_corr=1 if self.enable_nonorth_corr else 0,
            dt=float(self.dt),
            alpha_u=float(self.alpha_u),
            alpha_p=float(self.alpha_p),
            alpha_t=float(self.alpha_t),
            rho=float(self.rho),
            mu=float(self.mu),
            cp=float(self.cp),
            kappa=float(self.kappa),
            tol_rel=float(self.tol_rel),
            linear_tol=float(self.linear_tol),
            anderson_m=int(self.anderson_m),
            gcro_dr_k=int(self.gcro_dr_k),
            preconditioner_mode=int(self.preconditioner_mode),
            enable_mrf=1 if self.enable_mrf else 0,
            pseudo_cfl=float(self.pseudo_cfl),
            beta_thermal=float(self.beta_thermal),
            t_ref=float(self.t_ref),
        )
        c.mrf_omega[0], c.mrf_omega[1], c.mrf_omega[2] = (
            float(self.mrf_omega[0]),
            float(self.mrf_omega[1]),
            float(self.mrf_omega[2]),
        )
        c.mrf_origin[0], c.mrf_origin[1], c.mrf_origin[2] = (
            float(self.mrf_origin[0]),
            float(self.mrf_origin[1]),
            float(self.mrf_origin[2]),
        )
        c.gravity[0], c.gravity[1], c.gravity[2] = (
            float(self.gravity[0]),
            float(self.gravity[1]),
            float(self.gravity[2]),
        )
        return c


@dataclass
class PatchBC:
    name: str
    start_face: int
    num_faces: int
    bc_type: SolverPatchBcType = SolverPatchBcType.WALL_NOSLIP
    t_bc_type: SolverThermalBcType = SolverThermalBcType.ZERO_GRADIENT
    u_val: Tuple[float, float, float] = (0.0, 0.0, 0.0)
    p_val: float = 0.0
    t_val: float = 300.0
    q_val: float = 0.0
    region_id: int = 0
    patch_id: int = 0

    def to_c(self) -> SolverPatchBcC:
        c = SolverPatchBcC()
        c.start_face = int(self.start_face)
        c.num_faces = int(self.num_faces)
        c.bc_type = int(self.bc_type)
        c.t_bc_type = int(self.t_bc_type)
        c.u_val[0], c.u_val[1], c.u_val[2] = (
            float(self.u_val[0]),
            float(self.u_val[1]),
            float(self.u_val[2]),
        )
        c.p_val = float(self.p_val)
        c.t_val = float(self.t_val)
        c.q_val = float(self.q_val)
        c.region_id = int(self.region_id)
        c.patch_id = int(self.patch_id)
        c.name = self.name.encode("utf-8", errors="ignore")[:31]
        return c


@dataclass
class SolverResult:
    status: int
    iterations: int
    converged: bool
    pressure_solves: int
    n_seg0_fast: int
    n_seg1_corr: int
    n_seg2_halo_fast: int
    n_seg3_halo_corr: int
    residual_u: float
    residual_p: float
    residual_t: float
    max_continuity_err: float
    elapsed_ms: float
    mass_imbalance: float
    linear_iters_total: int = 0
    aa_steps_accepted: int = 0
    final_cfl: float = 0.0
    u: Optional[np.ndarray] = None
    p: Optional[np.ndarray] = None
    t: Optional[np.ndarray] = None
    phi: Optional[np.ndarray] = None
    face_mass: Optional[np.ndarray] = None

    @classmethod
    def from_report(cls, rep: SolverReportC, **fields: Any) -> "SolverResult":
        return cls(
            status=int(rep.status),
            iterations=int(rep.iterations),
            converged=bool(rep.converged),
            pressure_solves=int(rep.pressure_solves),
            n_seg0_fast=int(rep.n_seg0_fast),
            n_seg1_corr=int(rep.n_seg1_corr),
            n_seg2_halo_fast=int(rep.n_seg2_halo_fast),
            n_seg3_halo_corr=int(rep.n_seg3_halo_corr),
            residual_u=float(rep.residual_u),
            residual_p=float(rep.residual_p),
            residual_t=float(rep.residual_t),
            max_continuity_err=float(rep.max_continuity_err),
            elapsed_ms=float(rep.elapsed_ms),
            mass_imbalance=float(rep.mass_imbalance),
            linear_iters_total=int(rep.linear_iters_total),
            aa_steps_accepted=int(rep.aa_steps_accepted),
            final_cfl=float(rep.final_cfl),
            **fields,
        )


def _extract_mesh_arrays(
    mesh: Union[UnstructuredMesh, MeshHandle],
) -> Dict[str, Any]:
    if isinstance(mesh, MeshHandle):
        reg_view = mesh.cell_regions_view()
        return {
            "owner": np.ascontiguousarray(mesh.owner_view(), dtype=np.int64),
            "neighbour": np.ascontiguousarray(mesh.neighbour_view(), dtype=np.int64),
            "cell_centres": np.ascontiguousarray(mesh.cell_centres_view(), dtype=np.float64),
            "cell_volumes": np.ascontiguousarray(mesh.cell_volumes_view(), dtype=np.float64),
            "face_centres": np.ascontiguousarray(mesh.face_centres_view(), dtype=np.float64),
            "face_areas": np.ascontiguousarray(mesh.face_areas_view(), dtype=np.float64),
            "cell_regions": (
                np.ascontiguousarray(reg_view, dtype=np.int32)
                if reg_view is not None
                else None
            ),
            "boundaries": mesh.boundaries or {},
        }
    return {
        "owner": np.ascontiguousarray(mesh.owner, dtype=np.int64),
        "neighbour": np.ascontiguousarray(mesh.neighbour, dtype=np.int64),
        "cell_centres": np.ascontiguousarray(mesh.cell_centres, dtype=np.float64),
        "cell_volumes": np.ascontiguousarray(mesh.cell_volumes, dtype=np.float64),
        "face_centres": np.ascontiguousarray(mesh.face_centres, dtype=np.float64),
        "face_areas": np.ascontiguousarray(mesh.face_areas, dtype=np.float64),
        "cell_regions": (
            np.ascontiguousarray(mesh.cell_regions, dtype=np.int32)
            if mesh.cell_regions is not None
            else None
        ),
        "boundaries": mesh.boundaries or {},
    }


def _raise_on_status(dll: ctypes.CDLL, rc: int) -> None:
    if rc != 0:
        err = dll.cfd_solver_last_error()
        msg = err.decode("utf-8", errors="replace") if err else f"status={rc}"
        raise RuntimeError(f"cfd_solver_native failed (status={rc}): {msg}")


class NativeFVMSolver:
    """High-level wrapper over `cfd_solver_native`."""

    @staticmethod
    def verify_ad_complex_step() -> float:
        dll = get_solver_dll(strict_native=True)
        assert dll is not None
        out = ctypes.c_double(0.0)
        rc = dll.cfd_solver_verify_ad_complex_step(ctypes.byref(out))
        _raise_on_status(dll, int(rc))
        return float(out.value)

    @staticmethod
    def verify_jfnk_jvp_complex_step() -> float:
        dll = get_solver_dll(strict_native=True)
        assert dll is not None
        out = ctypes.c_double(0.0)
        rc = dll.cfd_solver_verify_jfnk_jvp_complex_step(ctypes.byref(out))
        _raise_on_status(dll, int(rc))
        return float(out.value)

    @staticmethod
    def solve_scalar_mms(
        mesh: Union[UnstructuredMesh, MeshHandle],
        gamma: float,
        source_cell: np.ndarray,
        bc_type_face: np.ndarray,
        bc_val_face: np.ndarray,
        u_const: Optional[Sequence[float]] = None,
        config: Optional[NativeSolverConfig] = None,
    ) -> SolverResult:
        dll = get_solver_dll(strict_native=True)
        assert dll is not None
        arrs = _extract_mesh_arrays(mesh)
        n_cells = int(len(arrs["cell_volumes"]))
        n_faces = int(len(arrs["owner"]))

        src_c = np.ascontiguousarray(source_cell, dtype=np.float64)
        bct_c = np.ascontiguousarray(bc_type_face, dtype=np.int32)
        bcv_c = np.ascontiguousarray(bc_val_face, dtype=np.float64)
        phi_out = np.zeros(n_cells, dtype=np.float64)
        u_arr = np.ascontiguousarray(u_const, dtype=np.float64) if u_const is not None else None

        cfg_c = (config or NativeSolverConfig(max_iters=40, tol_rel=1e-12, linear_tol=1e-12)).to_c()
        rep_c = SolverReportC()
        rc = dll.cfd_solver_run_scalar_mms(
            n_cells,
            n_faces,
            arrs["owner"].ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
            arrs["neighbour"].ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
            arrs["cell_centres"].ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            arrs["cell_volumes"].ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            arrs["face_centres"].ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            arrs["face_areas"].ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            float(gamma),
            u_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)) if u_arr is not None else None,
            src_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            bct_c.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            bcv_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            ctypes.byref(cfg_c),
            phi_out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            ctypes.byref(rep_c),
        )
        _raise_on_status(dll, int(rc))
        return SolverResult.from_report(rep_c, phi=phi_out)

    @staticmethod
    def solve_flow(
        mesh: Union[UnstructuredMesh, MeshHandle],
        config: Optional[NativeSolverConfig] = None,
        patch_bcs: Optional[Sequence[PatchBC]] = None,
        cell_kappa: Optional[np.ndarray] = None,
        cell_region: Optional[np.ndarray] = None,
        u_init: Optional[np.ndarray] = None,
        p_init: Optional[np.ndarray] = None,
        t_init: Optional[np.ndarray] = None,
    ) -> SolverResult:
        dll = get_solver_dll(strict_native=True)
        assert dll is not None
        arrs = _extract_mesh_arrays(mesh)
        n_cells = int(len(arrs["cell_volumes"]))
        n_faces = int(len(arrs["owner"]))

        cfg = config or NativeSolverConfig()
        cfg_c = cfg.to_c()

        bcs = list(patch_bcs or [])
        n_patches = len(bcs)
        bc_arr = (SolverPatchBcC * n_patches)(*[b.to_c() for b in bcs]) if n_patches > 0 else None

        reg_arr = (
            np.ascontiguousarray(cell_region, dtype=np.int32)
            if cell_region is not None
            else arrs["cell_regions"]
        )
        kap_arr = (
            np.ascontiguousarray(cell_kappa, dtype=np.float64)
            if cell_kappa is not None
            else None
        )

        u_io = (
            np.array(u_init, dtype=np.float64, copy=True, order="C")
            if u_init is not None
            else np.zeros((n_cells, 3), dtype=np.float64)
        )
        p_io = (
            np.array(p_init, dtype=np.float64, copy=True, order="C")
            if p_init is not None
            else np.zeros(n_cells, dtype=np.float64)
        )
        t_io = (
            (
                np.array(t_init, dtype=np.float64, copy=True, order="C")
                if t_init is not None
                else np.full(n_cells, 300.0, dtype=np.float64)
            )
            if cfg.enable_energy
            else None
        )
        face_mass_out = np.zeros(n_faces, dtype=np.float64)
        rep_c = SolverReportC()

        rc = dll.cfd_solver_run_flow(
            n_cells,
            n_faces,
            arrs["owner"].ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
            arrs["neighbour"].ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
            arrs["cell_centres"].ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            arrs["cell_volumes"].ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            arrs["face_centres"].ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            arrs["face_areas"].ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            kap_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)) if kap_arr is not None else None,
            reg_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)) if reg_arr is not None else None,
            n_patches,
            bc_arr,
            ctypes.byref(cfg_c),
            u_io.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            p_io.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            t_io.ctypes.data_as(ctypes.POINTER(ctypes.c_double)) if t_io is not None else None,
            face_mass_out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            ctypes.byref(rep_c),
        )
        _raise_on_status(dll, int(rc))
        return SolverResult.from_report(
            rep_c,
            u=u_io,
            p=p_io,
            t=t_io,
            face_mass=face_mass_out,
        )
