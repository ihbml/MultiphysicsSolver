"""Native C-ABI bindings for TopOpt connectivity and Brinkman-SST adjoint kernels."""

from __future__ import annotations

import ctypes
from dataclasses import dataclass
from typing import List, Optional, Tuple

import numpy as np

from backend.meshing.models import UnstructuredMesh
from backend.optimization.native_opt import _DBL_P, _I32_P, _I64_P, _check_rc, _mesh_arrays, _patches_c_array
from backend.solver.native_driver import PatchBC, SolverPatchBcC, get_solver_dll


@dataclass
class ConnectivityConfig:
    """Configuration for virtual connectivity diffusion filtering (mode 0/1)."""

    mode: int = 0
    max_cg_iters: int = 4000
    d_min: float = 1e-5
    d_max: float = 1.0
    p_interp: float = 3.0
    ks_rho: float = 20.0
    phi_limit: float = 1.0
    cg_tol: float = 1e-13


@dataclass
class ConnectivityResult:
    """Connectivity field, exact sensitivity, and CG convergence telemetry."""

    phi: np.ndarray
    dg_dgamma: np.ndarray
    cg_iters: int
    converged: bool
    rel_res: float
    phi_max: float
    phi_ks: float
    g_conn: float


@dataclass
class BrinkmanSstConfig:
    """Configuration for Brinkman-consistent k-omega SST turbulence adjoint."""

    max_newton_iters: int = 40
    max_lin_iters: int = 200
    rho: float = 1.0
    nu: float = 1e-3
    alpha_turb_max: float = 1e4
    q_turb: float = 0.1
    omega_wall: float = 1e3
    k_inlet: float = 1e-2
    omega_inlet: float = 10.0
    y_wall_min: float = 1e-4
    tol_primal: float = 1e-12
    tol_adjoint: float = 1e-12
    w_k_obj: float = 1.0
    w_nut_obj: float = 1.0

    def to_c_arrays(self) -> Tuple[np.ndarray, np.ndarray]:
        """Packs config into exact ``(cfg_doubles[12], cfg_ints[2])`` ABI buffers."""
        cfg_d = np.ascontiguousarray(
            [self.rho, self.nu, self.alpha_turb_max, self.q_turb, self.omega_wall,
             self.k_inlet, self.omega_inlet, self.y_wall_min, self.tol_primal,
             self.tol_adjoint, self.w_k_obj, self.w_nut_obj],
            dtype=np.float64,
        )
        cfg_i = np.ascontiguousarray([self.max_newton_iters, self.max_lin_iters], dtype=np.int32)
        return cfg_d, cfg_i


@dataclass
class BrinkmanSstResult:
    """Converged (k, omega, nu_t), exact dJ/dgamma, and solver telemetry."""

    k: np.ndarray
    omega: np.ndarray
    nu_t: np.ndarray
    dJ_dgamma: np.ndarray
    newton_iters: int
    primal_converged: bool
    adjoint_converged: bool
    primal_res: float
    adjoint_res: float
    objective: float
    k_solid_ratio: float
    omega_solid_ratio: float
    nut_solid_max: float


def _bind_topopt_advanced(dll: ctypes.CDLL) -> None:
    """Binds connectivity and Brinkman-SST C-ABI symbols once per DLL handle."""
    if getattr(dll, "_topopt_advanced_bound", False):
        return
    pbc_p = ctypes.POINTER(SolverPatchBcC)
    mesh_sig = [ctypes.c_int64, ctypes.c_int64, _I64_P, _I64_P, _DBL_P, _DBL_P, _DBL_P, _DBL_P, ctypes.c_int32, pbc_p]
    dll.cfd_solver_opt_connectivity_eval.argtypes = mesh_sig + [
        _DBL_P, ctypes.c_int32, ctypes.c_int32, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, _DBL_P, _DBL_P, _DBL_P,
    ]
    dll.cfd_solver_opt_connectivity_verify_cs.argtypes = mesh_sig + [
        _DBL_P, ctypes.c_int32, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double, ctypes.c_double, _DBL_P,
    ]
    dll.cfd_solver_opt_brinkman_sst_eval.argtypes = mesh_sig + [
        _DBL_P, _DBL_P, _DBL_P, _I32_P, _DBL_P, _DBL_P, _DBL_P, _DBL_P, _DBL_P,
    ]
    dll.cfd_solver_opt_brinkman_sst_verify_cs.argtypes = mesh_sig + [_DBL_P, _DBL_P, _DBL_P, _I32_P, _DBL_P]
    for sym in (
        "cfd_solver_opt_connectivity_eval", "cfd_solver_opt_connectivity_verify_cs",
        "cfd_solver_opt_brinkman_sst_eval", "cfd_solver_opt_brinkman_sst_verify_cs",
    ):
        getattr(dll, sym).restype = ctypes.c_int32
    dll._topopt_advanced_bound = True


def _mesh_ptrs(owner: np.ndarray, nbr: np.ndarray, cc: np.ndarray, cv: np.ndarray, fc: np.ndarray, fa: np.ndarray):
    arrs = (
        np.ascontiguousarray(owner, dtype=np.int64), np.ascontiguousarray(nbr, dtype=np.int64),
        np.ascontiguousarray(cc, dtype=np.float64), np.ascontiguousarray(cv, dtype=np.float64),
        np.ascontiguousarray(fc, dtype=np.float64), np.ascontiguousarray(fa, dtype=np.float64),
    )
    ptrs = (
        arrs[0].ctypes.data_as(_I64_P), arrs[1].ctypes.data_as(_I64_P),
        arrs[2].ctypes.data_as(_DBL_P), arrs[3].ctypes.data_as(_DBL_P),
        arrs[4].ctypes.data_as(_DBL_P), arrs[5].ctypes.data_as(_DBL_P),
    )
    return arrs, ptrs


def eval_connectivity_raw(
    n_cells: int, n_faces: int, owner: np.ndarray, neighbour: np.ndarray, cell_centres: np.ndarray,
    cell_volumes: np.ndarray, face_centres: np.ndarray, face_areas: np.ndarray,
    n_patches: int, patches: ctypes.Array, gamma_bar: np.ndarray, cfg: ConnectivityConfig,
) -> ConnectivityResult:
    """Evaluates connectivity diffusion field and exact IFT adjoint on raw arrays."""
    dll = get_solver_dll(strict_native=True); _bind_topopt_advanced(dll)
    _a, ptrs = _mesh_ptrs(owner, neighbour, cell_centres, cell_volumes, face_centres, face_areas)
    gb = np.ascontiguousarray(gamma_bar, dtype=np.float64)
    phi_out, dg_out, tel = np.zeros(n_cells), np.zeros(n_cells), np.zeros(6)
    rc = dll.cfd_solver_opt_connectivity_eval(
        int(n_cells), int(n_faces), *ptrs, int(n_patches), patches, gb.ctypes.data_as(_DBL_P),
        int(cfg.mode), int(cfg.max_cg_iters), float(cfg.d_min), float(cfg.d_max),
        float(cfg.p_interp), float(cfg.ks_rho), float(cfg.phi_limit), float(cfg.cg_tol),
        phi_out.ctypes.data_as(_DBL_P), dg_out.ctypes.data_as(_DBL_P), tel.ctypes.data_as(_DBL_P),
    )
    _check_rc(dll, rc, "cfd_solver_opt_connectivity_eval")
    return ConnectivityResult(
        phi=phi_out, dg_dgamma=dg_out, cg_iters=int(tel[0]), converged=bool(tel[1] != 0.0),
        rel_res=float(tel[2]), phi_max=float(tel[3]), phi_ks=float(tel[4]), g_conn=float(tel[5]),
    )


def eval_connectivity(mesh: UnstructuredMesh, patches: List[PatchBC], gamma_bar: np.ndarray,
                      cfg: Optional[ConnectivityConfig] = None) -> ConnectivityResult:
    """Evaluates connectivity constraint and adjoint sensitivity on an ``UnstructuredMesh``."""
    nc, nf, owner, nbr, cc, cv, fc, fa = _mesh_arrays(mesh)
    return eval_connectivity_raw(nc, nf, owner, nbr, cc, cv, fc, fa, *_patches_c_array(patches), gamma_bar, cfg or ConnectivityConfig())


def verify_connectivity_cs_raw(
    n_cells: int, n_faces: int, owner: np.ndarray, neighbour: np.ndarray, cell_centres: np.ndarray,
    cell_volumes: np.ndarray, face_centres: np.ndarray, face_areas: np.ndarray,
    n_patches: int, patches: ctypes.Array, gamma_bar: np.ndarray, cfg: ConnectivityConfig,
) -> float:
    """Verifies connectivity adjoint against complex-step differentiation (raw arrays)."""
    dll = get_solver_dll(strict_native=True); _bind_topopt_advanced(dll)
    _a, ptrs = _mesh_ptrs(owner, neighbour, cell_centres, cell_volumes, face_centres, face_areas)
    gb = np.ascontiguousarray(gamma_bar, dtype=np.float64)
    max_diff = np.zeros(1, dtype=np.float64)
    rc = dll.cfd_solver_opt_connectivity_verify_cs(
        int(n_cells), int(n_faces), *ptrs, int(n_patches), patches, gb.ctypes.data_as(_DBL_P),
        int(cfg.mode), float(cfg.d_min), float(cfg.d_max), float(cfg.p_interp),
        float(cfg.ks_rho), float(cfg.phi_limit), max_diff.ctypes.data_as(_DBL_P),
    )
    _check_rc(dll, rc, "cfd_solver_opt_connectivity_verify_cs")
    return float(max_diff[0])


def verify_connectivity_cs(mesh: UnstructuredMesh, patches: List[PatchBC], gamma_bar: np.ndarray,
                           cfg: Optional[ConnectivityConfig] = None) -> float:
    """Verifies connectivity adjoint against complex-step differentiation."""
    nc, nf, owner, nbr, cc, cv, fc, fa = _mesh_arrays(mesh)
    return verify_connectivity_cs_raw(nc, nf, owner, nbr, cc, cv, fc, fa, *_patches_c_array(patches), gamma_bar, cfg or ConnectivityConfig())


def eval_brinkman_sst_raw(
    n_cells: int, n_faces: int, owner: np.ndarray, neighbour: np.ndarray, cell_centres: np.ndarray,
    cell_volumes: np.ndarray, face_centres: np.ndarray, face_areas: np.ndarray,
    n_patches: int, patches: ctypes.Array, u_field: np.ndarray, gamma_bar: np.ndarray,
    cfg: BrinkmanSstConfig, k_init: Optional[np.ndarray] = None, omega_init: Optional[np.ndarray] = None,
) -> BrinkmanSstResult:
    """Solves Brinkman-consistent k-omega SST and exact IFT adjoint on raw arrays."""
    dll = get_solver_dll(strict_native=True); _bind_topopt_advanced(dll)
    _a, ptrs = _mesh_ptrs(owner, neighbour, cell_centres, cell_volumes, face_centres, face_areas)
    u_arr = np.ascontiguousarray(u_field, dtype=np.float64).reshape(-1)
    gb = np.ascontiguousarray(gamma_bar, dtype=np.float64)
    cfg_d, cfg_i = cfg.to_c_arrays()
    k_io = np.full(n_cells, cfg.k_inlet) if k_init is None else np.ascontiguousarray(k_init, dtype=np.float64).copy()
    w_io = np.full(n_cells, cfg.omega_inlet) if omega_init is None else np.ascontiguousarray(omega_init, dtype=np.float64).copy()
    nut_out, dj_out, tel = np.zeros(n_cells), np.zeros(n_cells), np.zeros(9)
    rc = dll.cfd_solver_opt_brinkman_sst_eval(
        int(n_cells), int(n_faces), *ptrs, int(n_patches), patches, u_arr.ctypes.data_as(_DBL_P),
        gb.ctypes.data_as(_DBL_P), cfg_d.ctypes.data_as(_DBL_P), cfg_i.ctypes.data_as(_I32_P),
        k_io.ctypes.data_as(_DBL_P), w_io.ctypes.data_as(_DBL_P),
        nut_out.ctypes.data_as(_DBL_P), dj_out.ctypes.data_as(_DBL_P), tel.ctypes.data_as(_DBL_P),
    )
    _check_rc(dll, rc, "cfd_solver_opt_brinkman_sst_eval")
    return BrinkmanSstResult(
        k=k_io, omega=w_io, nu_t=nut_out, dJ_dgamma=dj_out,
        newton_iters=int(tel[0]), primal_converged=bool(tel[1] != 0.0), adjoint_converged=bool(tel[2] != 0.0),
        primal_res=float(tel[3]), adjoint_res=float(tel[4]), objective=float(tel[5]),
        k_solid_ratio=float(tel[6]), omega_solid_ratio=float(tel[7]), nut_solid_max=float(tel[8]),
    )


def eval_brinkman_sst(mesh: UnstructuredMesh, patches: List[PatchBC], u_field: np.ndarray, gamma_bar: np.ndarray,
                      cfg: Optional[BrinkmanSstConfig] = None, k_init: Optional[np.ndarray] = None,
                      omega_init: Optional[np.ndarray] = None) -> BrinkmanSstResult:
    """Solves Brinkman-consistent k-omega SST and exact IFT adjoint on an ``UnstructuredMesh``."""
    nc, nf, owner, nbr, cc, cv, fc, fa = _mesh_arrays(mesh)
    return eval_brinkman_sst_raw(nc, nf, owner, nbr, cc, cv, fc, fa, *_patches_c_array(patches), u_field, gamma_bar, cfg or BrinkmanSstConfig(), k_init, omega_init)


def verify_brinkman_sst_cs_raw(
    n_cells: int, n_faces: int, owner: np.ndarray, neighbour: np.ndarray, cell_centres: np.ndarray,
    cell_volumes: np.ndarray, face_centres: np.ndarray, face_areas: np.ndarray,
    n_patches: int, patches: ctypes.Array, u_field: np.ndarray, gamma_bar: np.ndarray, cfg: BrinkmanSstConfig,
) -> float:
    """Verifies Brinkman-SST adjoint against complex-step differentiation (raw arrays)."""
    dll = get_solver_dll(strict_native=True); _bind_topopt_advanced(dll)
    _a, ptrs = _mesh_ptrs(owner, neighbour, cell_centres, cell_volumes, face_centres, face_areas)
    u_arr = np.ascontiguousarray(u_field, dtype=np.float64).reshape(-1)
    gb = np.ascontiguousarray(gamma_bar, dtype=np.float64)
    cfg_d, cfg_i = cfg.to_c_arrays()
    max_diff = np.zeros(1, dtype=np.float64)
    rc = dll.cfd_solver_opt_brinkman_sst_verify_cs(
        int(n_cells), int(n_faces), *ptrs, int(n_patches), patches, u_arr.ctypes.data_as(_DBL_P),
        gb.ctypes.data_as(_DBL_P), cfg_d.ctypes.data_as(_DBL_P), cfg_i.ctypes.data_as(_I32_P),
        max_diff.ctypes.data_as(_DBL_P),
    )
    _check_rc(dll, rc, "cfd_solver_opt_brinkman_sst_verify_cs")
    return float(max_diff[0])


def verify_brinkman_sst_cs(mesh: UnstructuredMesh, patches: List[PatchBC], u_field: np.ndarray, gamma_bar: np.ndarray,
                           cfg: Optional[BrinkmanSstConfig] = None) -> float:
    """Verifies Brinkman-SST adjoint against complex-step differentiation."""
    nc, nf, owner, nbr, cc, cv, fc, fa = _mesh_arrays(mesh)
    return verify_brinkman_sst_cs_raw(nc, nf, owner, nbr, cc, cv, fc, fa, *_patches_c_array(patches), u_field, gamma_bar, cfg or BrinkmanSstConfig())
