"""Native C-ABI bindings for Phase 4 Stage 1 topology optimization kernels."""

from __future__ import annotations

import ctypes
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

import numpy as np

from backend.meshing.models import UnstructuredMesh
from backend.solver.native_driver import PatchBC, SolverPatchBcC, get_solver_dll

_I64_P = ctypes.POINTER(ctypes.c_int64)
_I32_P = ctypes.POINTER(ctypes.c_int32)
_DBL_P = ctypes.POINTER(ctypes.c_double)


class SolverOptBrinkmanConfigC(ctypes.Structure):
    """192-byte C-ABI configuration struct matching `abi/cfd_abi.toml`."""

    _fields_ = [
        ("max_newton_iters", ctypes.c_int32),
        ("max_gmres_iters", ctypes.c_int32),
        ("gmres_restart", ctypes.c_int32),
        ("include_rhie_chow_d_gamma", ctypes.c_int32),
        ("solve_adjoint", ctypes.c_int32),
        ("pad0", ctypes.c_int32),
        ("rho", ctypes.c_double),
        ("mu", ctypes.c_double),
        ("cp", ctypes.c_double),
        ("k_fluid", ctypes.c_double),
        ("k_solid", ctypes.c_double),
        ("alpha_min", ctypes.c_double),
        ("alpha_max", ctypes.c_double),
        ("q_alpha", ctypes.c_double),
        ("q_k", ctypes.c_double),
        ("q_vol_fluid", ctypes.c_double),
        ("q_vol_solid", ctypes.c_double),
        ("tol_primal", ctypes.c_double),
        ("tol_adjoint", ctypes.c_double),
        ("w_dp", ctypes.c_double),
        ("w_t_mean", ctypes.c_double),
        ("w_t_comp", ctypes.c_double),
        ("w_ks", ctypes.c_double),
        ("ks_rho", ctypes.c_double),
        ("t_ref", ctypes.c_double),
        ("eps_upw", ctypes.c_double),
        ("eps_conv", ctypes.c_double),
    ]


class SolverOptHelmholtzConfigC(ctypes.Structure):
    """48-byte C-ABI configuration struct matching `abi/cfd_abi.toml`."""

    _fields_ = [
        ("max_cg_iters", ctypes.c_int32),
        ("use_heaviside", ctypes.c_int32),
        ("r_filter", ctypes.c_double),
        ("beta", ctypes.c_double),
        ("eta", ctypes.c_double),
        ("cg_tol", ctypes.c_double),
        ("pad0", ctypes.c_double),
    ]


class SolverOptReportC(ctypes.Structure):
    """96-byte C-ABI report struct matching `abi/cfd_abi.toml`."""

    _fields_ = [
        ("status", ctypes.c_int32),
        ("primal_converged", ctypes.c_int32),
        ("adjoint_converged", ctypes.c_int32),
        ("newton_iters", ctypes.c_int32),
        ("gmres_iters_total", ctypes.c_int32),
        ("pad0", ctypes.c_int32),
        ("objective", ctypes.c_double),
        ("primal_res_rel", ctypes.c_double),
        ("adjoint_res_rel", ctypes.c_double),
        ("pressure_drop_pa", ctypes.c_double),
        ("t_mean_k", ctypes.c_double),
        ("t_ks_k", ctypes.c_double),
        ("max_solid_vel_ratio", ctypes.c_double),
        ("elapsed_ms", ctypes.c_double),
        ("pad1", ctypes.c_double),
    ]


@dataclass
class BrinkmanOptConfig:
    """High-level configuration for coupled ``(u, p, T)`` Brinkman optimization."""

    max_newton_iters: int = 35
    max_gmres_iters: int = 400
    gmres_restart: int = 60
    include_rhie_chow_d_gamma: bool = True
    solve_adjoint: bool = True
    rho: float = 1.0
    mu: float = 0.02
    cp: float = 1000.0
    k_fluid: float = 0.6
    k_solid: float = 12.0
    alpha_min: float = 0.0
    alpha_max: float = 2.5e4
    q_alpha: float = 0.1
    q_k: float = 0.5
    q_vol_fluid: float = 0.0
    q_vol_solid: float = 0.0
    tol_primal: float = 1e-12
    tol_adjoint: float = 1e-12
    w_dp: float = 1.0
    w_t_mean: float = 0.0
    w_t_comp: float = 0.0
    w_ks: float = 0.0
    ks_rho: float = 0.5
    t_ref: float = 300.0
    eps_upw: float = 1e-6
    eps_conv: float = 1e-6

    def to_c(self, *, solve_adjoint: Optional[bool] = None) -> SolverOptBrinkmanConfigC:
        """Converts this config into its 192-byte C-ABI struct."""
        adj = self.solve_adjoint if solve_adjoint is None else bool(solve_adjoint)
        return SolverOptBrinkmanConfigC(
            max_newton_iters=int(self.max_newton_iters),
            max_gmres_iters=int(self.max_gmres_iters),
            gmres_restart=int(self.gmres_restart),
            include_rhie_chow_d_gamma=1 if self.include_rhie_chow_d_gamma else 0,
            solve_adjoint=1 if adj else 0,
            pad0=0,
            rho=float(self.rho),
            mu=float(self.mu),
            cp=float(self.cp),
            k_fluid=float(self.k_fluid),
            k_solid=float(self.k_solid),
            alpha_min=float(self.alpha_min),
            alpha_max=float(self.alpha_max),
            q_alpha=float(self.q_alpha),
            q_k=float(self.q_k),
            q_vol_fluid=float(self.q_vol_fluid),
            q_vol_solid=float(self.q_vol_solid),
            tol_primal=float(self.tol_primal),
            tol_adjoint=float(self.tol_adjoint),
            w_dp=float(self.w_dp),
            w_t_mean=float(self.w_t_mean),
            w_t_comp=float(self.w_t_comp),
            w_ks=float(self.w_ks),
            ks_rho=float(self.ks_rho),
            t_ref=float(self.t_ref),
            eps_upw=float(self.eps_upw),
            eps_conv=float(self.eps_conv),
        )


def _bind_phase4(dll: ctypes.CDLL) -> None:
    """Binds Phase 4 native C-ABI symbols once per DLL handle."""
    if getattr(dll, "_phase4_opt_bound", False):
        return
    pbc_p = ctypes.POINTER(SolverPatchBcC)
    bcfg_p = ctypes.POINTER(SolverOptBrinkmanConfigC)
    hcfg_p = ctypes.POINTER(SolverOptHelmholtzConfigC)
    rep_p = ctypes.POINTER(SolverOptReportC)

    dll.cfd_solver_opt_brinkman_eval.argtypes = [
        ctypes.c_int64, ctypes.c_int64, _I64_P, _I64_P,
        _DBL_P, _DBL_P, _DBL_P, _DBL_P,
        ctypes.c_int32, pbc_p, _DBL_P, bcfg_p,
        _DBL_P, _DBL_P, _DBL_P, _DBL_P, rep_p,
    ]
    dll.cfd_solver_opt_brinkman_eval.restype = ctypes.c_int32

    dll.cfd_solver_opt_helmholtz_forward.argtypes = [
        ctypes.c_int64, ctypes.c_int64, _I64_P, _I64_P,
        _DBL_P, _DBL_P, _DBL_P, _DBL_P,
        _DBL_P, _I32_P, hcfg_p, _DBL_P, _DBL_P, _I32_P,
    ]
    dll.cfd_solver_opt_helmholtz_forward.restype = ctypes.c_int32

    dll.cfd_solver_opt_helmholtz_adjoint.argtypes = [
        ctypes.c_int64, ctypes.c_int64, _I64_P, _I64_P,
        _DBL_P, _DBL_P, _DBL_P, _DBL_P,
        _DBL_P, _DBL_P, _I32_P, hcfg_p, _DBL_P, _I32_P,
    ]
    dll.cfd_solver_opt_helmholtz_adjoint.restype = ctypes.c_int32

    dll.cfd_solver_opt_gcmma_subsolve.argtypes = [
        ctypes.c_int32, ctypes.c_int32,
        _DBL_P, _DBL_P, _DBL_P, _DBL_P, _DBL_P, _DBL_P, _DBL_P,
        ctypes.c_double, _DBL_P, _DBL_P, _DBL_P,
        ctypes.c_double, _DBL_P, ctypes.c_double, _DBL_P, _DBL_P, _DBL_P,
        ctypes.c_double, _DBL_P, _DBL_P, _DBL_P, _DBL_P, _I32_P,
    ]
    dll.cfd_solver_opt_gcmma_subsolve.restype = ctypes.c_int32

    dll.cfd_solver_opt_verify_complex_step.argtypes = [
        ctypes.c_int64, ctypes.c_int64, _I64_P, _I64_P,
        _DBL_P, _DBL_P, _DBL_P, _DBL_P,
        ctypes.c_int32, pbc_p, _DBL_P, _I32_P, hcfg_p, bcfg_p,
        ctypes.c_int32, _I32_P, _DBL_P, _DBL_P, _DBL_P, _DBL_P,
    ]
    dll.cfd_solver_opt_verify_complex_step.restype = ctypes.c_int32

    dll.cfd_solver_opt_shape_eval.argtypes = [
        ctypes.c_int64, _DBL_P,
        ctypes.c_int64, ctypes.c_int64, _I64_P, _I64_P, _I64_P, _I64_P,
        ctypes.c_int32, pbc_p, _DBL_P, bcfg_p,
        _DBL_P, _DBL_P, _DBL_P, _DBL_P, _DBL_P, rep_p,
    ]
    dll.cfd_solver_opt_shape_eval.restype = ctypes.c_int32

    dll.cfd_solver_opt_shape_verify_complex_step.argtypes = [
        ctypes.c_int64, _DBL_P,
        ctypes.c_int64, ctypes.c_int64, _I64_P, _I64_P, _I64_P, _I64_P,
        ctypes.c_int32, pbc_p, _DBL_P, bcfg_p,
        ctypes.c_int32, _I32_P, _DBL_P, _DBL_P, _DBL_P, _DBL_P,
    ]
    dll.cfd_solver_opt_shape_verify_complex_step.restype = ctypes.c_int32
    dll._phase4_opt_bound = True


def _mesh_arrays(
    mesh: UnstructuredMesh,
) -> Tuple[int, int, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Extracts contiguous C-order FVM mesh arrays for FFI."""
    owner = np.ascontiguousarray(mesh.owner, dtype=np.int64)
    neighbour = np.ascontiguousarray(mesh.neighbour, dtype=np.int64)
    cc = np.ascontiguousarray(mesh.cell_centres, dtype=np.float64)
    cv = np.ascontiguousarray(mesh.cell_volumes, dtype=np.float64)
    fc = np.ascontiguousarray(mesh.face_centres, dtype=np.float64)
    fa = np.ascontiguousarray(mesh.face_areas, dtype=np.float64)
    return int(mesh.num_cells), int(mesh.num_faces), owner, neighbour, cc, cv, fc, fa


def _patches_c_array(patches: List[PatchBC]) -> Tuple[int, ctypes.Array]:
    """Converts Python `PatchBC` list to a C-ABI `SolverPatchBcC` array."""
    n_p = len(patches)
    arr = (SolverPatchBcC * n_p)()
    for i, p in enumerate(patches):
        arr[i] = p.to_c()
    return n_p, arr


def _check_rc(dll: ctypes.CDLL, rc: int, label: str) -> None:
    """Raises RuntimeError with native error text on non-zero return code."""
    if rc != 0:
        err = dll.cfd_solver_last_error().decode("utf-8", errors="replace")
        raise RuntimeError(f"{label} failed (rc={rc}): {err}")


def native_brinkman_eval(
    mesh: UnstructuredMesh,
    patches: List[PatchBC],
    gamma_bar: np.ndarray,
    cfg: BrinkmanOptConfig,
    u_io: np.ndarray,
    p_io: np.ndarray,
    t_io: np.ndarray,
    *,
    solve_adjoint: bool = True,
) -> Tuple[SolverOptReportC, Optional[np.ndarray]]:
    """Invokes `cfd_solver_opt_brinkman_eval` in place on warm-start buffers."""
    dll = get_solver_dll(strict_native=True)
    _bind_phase4(dll)
    nc, nf, owner, nbr, cc, cv, fc, fa = _mesh_arrays(mesh)
    n_p, p_arr = _patches_c_array(patches)
    gb = np.ascontiguousarray(gamma_bar, dtype=np.float64)
    c_cfg = cfg.to_c(solve_adjoint=solve_adjoint)
    grad = np.zeros(nc, dtype=np.float64) if solve_adjoint else None
    rep = SolverOptReportC()

    rc = dll.cfd_solver_opt_brinkman_eval(
        nc, nf,
        owner.ctypes.data_as(_I64_P), nbr.ctypes.data_as(_I64_P),
        cc.ctypes.data_as(_DBL_P), cv.ctypes.data_as(_DBL_P),
        fc.ctypes.data_as(_DBL_P), fa.ctypes.data_as(_DBL_P),
        n_p, p_arr,
        gb.ctypes.data_as(_DBL_P), ctypes.byref(c_cfg),
        u_io.ctypes.data_as(_DBL_P), p_io.ctypes.data_as(_DBL_P), t_io.ctypes.data_as(_DBL_P),
        grad.ctypes.data_as(_DBL_P) if grad is not None else ctypes.cast(0, _DBL_P),
        ctypes.byref(rep),
    )
    _check_rc(dll, rc, "cfd_solver_opt_brinkman_eval")
    return rep, grad


def native_helmholtz_forward(
    mesh: UnstructuredMesh,
    x_in: np.ndarray,
    cfg: SolverOptHelmholtzConfigC,
    non_design_mask: Optional[np.ndarray] = None,
) -> Tuple[np.ndarray, np.ndarray, int]:
    """Invokes `cfd_solver_opt_helmholtz_forward`."""
    dll = get_solver_dll(strict_native=True)
    _bind_phase4(dll)
    nc, nf, owner, nbr, cc, cv, fc, fa = _mesh_arrays(mesh)
    xv = np.ascontiguousarray(x_in, dtype=np.float64)
    mask = (
        np.ascontiguousarray(non_design_mask, dtype=np.int32)
        if non_design_mask is not None
        else None
    )
    gt = np.zeros(nc, dtype=np.float64)
    gb = np.zeros(nc, dtype=np.float64)
    cg_iters = ctypes.c_int32(0)

    rc = dll.cfd_solver_opt_helmholtz_forward(
        nc, nf,
        owner.ctypes.data_as(_I64_P), nbr.ctypes.data_as(_I64_P),
        cc.ctypes.data_as(_DBL_P), cv.ctypes.data_as(_DBL_P),
        fc.ctypes.data_as(_DBL_P), fa.ctypes.data_as(_DBL_P),
        xv.ctypes.data_as(_DBL_P),
        mask.ctypes.data_as(_I32_P) if mask is not None else ctypes.cast(0, _I32_P),
        ctypes.byref(cfg),
        gt.ctypes.data_as(_DBL_P), gb.ctypes.data_as(_DBL_P),
        ctypes.byref(cg_iters),
    )
    _check_rc(dll, rc, "cfd_solver_opt_helmholtz_forward")
    return gt, gb, int(cg_iters.value)


def native_helmholtz_adjoint(
    mesh: UnstructuredMesh,
    gamma_tilde: np.ndarray,
    v_gamma_bar: np.ndarray,
    cfg: SolverOptHelmholtzConfigC,
    non_design_mask: Optional[np.ndarray] = None,
) -> Tuple[np.ndarray, int]:
    """Invokes `cfd_solver_opt_helmholtz_adjoint`."""
    dll = get_solver_dll(strict_native=True)
    _bind_phase4(dll)
    nc, nf, owner, nbr, cc, cv, fc, fa = _mesh_arrays(mesh)
    gt = np.ascontiguousarray(gamma_tilde, dtype=np.float64)
    vb = np.ascontiguousarray(v_gamma_bar, dtype=np.float64)
    mask = (
        np.ascontiguousarray(non_design_mask, dtype=np.int32)
        if non_design_mask is not None
        else None
    )
    dx = np.zeros(nc, dtype=np.float64)
    cg_iters = ctypes.c_int32(0)

    rc = dll.cfd_solver_opt_helmholtz_adjoint(
        nc, nf,
        owner.ctypes.data_as(_I64_P), nbr.ctypes.data_as(_I64_P),
        cc.ctypes.data_as(_DBL_P), cv.ctypes.data_as(_DBL_P),
        fc.ctypes.data_as(_DBL_P), fa.ctypes.data_as(_DBL_P),
        gt.ctypes.data_as(_DBL_P), vb.ctypes.data_as(_DBL_P),
        mask.ctypes.data_as(_I32_P) if mask is not None else ctypes.cast(0, _I32_P),
        ctypes.byref(cfg),
        dx.ctypes.data_as(_DBL_P),
        ctypes.byref(cg_iters),
    )
    _check_rc(dll, rc, "cfd_solver_opt_helmholtz_adjoint")
    return dx, int(cg_iters.value)


def native_gcmma_subsolve(
    xval: np.ndarray,
    xmin: np.ndarray,
    xmax: np.ndarray,
    low: np.ndarray,
    upp: np.ndarray,
    alfa: np.ndarray,
    beta: np.ndarray,
    f0val: float,
    df0dx: np.ndarray,
    fval: np.ndarray,
    dfdx: np.ndarray,
    raa0: float,
    raa: np.ndarray,
    a0: float,
    a: np.ndarray,
    c: np.ndarray,
    d: np.ndarray,
    epsimin: float = 1e-7,
) -> Tuple[np.ndarray, float, np.ndarray, float, int]:
    """Invokes `cfd_solver_opt_gcmma_subsolve` for Svanberg (2002) GCMMA."""
    dll = get_solver_dll(strict_native=True)
    _bind_phase4(dll)
    n = int(xval.size)
    m = int(fval.size)

    xval_c = np.ascontiguousarray(xval, dtype=np.float64)
    xmin_c = np.ascontiguousarray(xmin, dtype=np.float64)
    xmax_c = np.ascontiguousarray(xmax, dtype=np.float64)
    low_c = np.ascontiguousarray(low, dtype=np.float64)
    upp_c = np.ascontiguousarray(upp, dtype=np.float64)
    alfa_c = np.ascontiguousarray(alfa, dtype=np.float64)
    beta_c = np.ascontiguousarray(beta, dtype=np.float64)
    df0_c = np.ascontiguousarray(df0dx, dtype=np.float64)
    fval_c = np.ascontiguousarray(fval, dtype=np.float64)
    dfdx_c = np.ascontiguousarray(dfdx, dtype=np.float64)
    raa_c = np.ascontiguousarray(raa, dtype=np.float64)
    a_c = np.ascontiguousarray(a, dtype=np.float64)
    c_c = np.ascontiguousarray(c, dtype=np.float64)
    d_c = np.ascontiguousarray(d, dtype=np.float64)

    x_new = np.zeros(n, dtype=np.float64)
    f0_approx = ctypes.c_double(0.0)
    fi_approx = np.zeros(m, dtype=np.float64)
    w_factor = ctypes.c_double(0.0)
    nit = ctypes.c_int32(0)

    null_d = ctypes.cast(0, _DBL_P)
    rc = dll.cfd_solver_opt_gcmma_subsolve(
        n, m,
        xval_c.ctypes.data_as(_DBL_P), xmin_c.ctypes.data_as(_DBL_P),
        xmax_c.ctypes.data_as(_DBL_P), low_c.ctypes.data_as(_DBL_P),
        upp_c.ctypes.data_as(_DBL_P), alfa_c.ctypes.data_as(_DBL_P),
        beta_c.ctypes.data_as(_DBL_P),
        float(f0val), df0_c.ctypes.data_as(_DBL_P),
        fval_c.ctypes.data_as(_DBL_P) if m > 0 else null_d,
        dfdx_c.ctypes.data_as(_DBL_P) if m > 0 else null_d,
        float(raa0), raa_c.ctypes.data_as(_DBL_P) if m > 0 else null_d,
        float(a0),
        a_c.ctypes.data_as(_DBL_P) if m > 0 else null_d,
        c_c.ctypes.data_as(_DBL_P) if m > 0 else null_d,
        d_c.ctypes.data_as(_DBL_P) if m > 0 else null_d,
        float(epsimin),
        x_new.ctypes.data_as(_DBL_P),
        ctypes.byref(f0_approx),
        fi_approx.ctypes.data_as(_DBL_P) if m > 0 else null_d,
        ctypes.byref(w_factor),
        ctypes.byref(nit),
    )
    _check_rc(dll, rc, "cfd_solver_opt_gcmma_subsolve")
    return x_new, float(f0_approx.value), fi_approx, float(w_factor.value), int(nit.value)


def native_verify_complex_step(
    mesh: UnstructuredMesh,
    patches: List[PatchBC],
    x_in: np.ndarray,
    helm_cfg: SolverOptHelmholtzConfigC,
    brink_cfg: BrinkmanOptConfig,
    probe_cells: np.ndarray,
    non_design_mask: Optional[np.ndarray] = None,
) -> Dict[str, Any]:
    """Invokes `cfd_solver_opt_verify_complex_step` for Gate-2 verification."""
    dll = get_solver_dll(strict_native=True)
    _bind_phase4(dll)
    nc, nf, owner, nbr, cc, cv, fc, fa = _mesh_arrays(mesh)
    n_p, p_arr = _patches_c_array(patches)
    xv = np.ascontiguousarray(x_in, dtype=np.float64)
    mask = (
        np.ascontiguousarray(non_design_mask, dtype=np.int32)
        if non_design_mask is not None
        else None
    )
    probes = np.ascontiguousarray(probe_cells, dtype=np.int32)
    n_probes = int(probes.size)
    g_adj = np.zeros(n_probes, dtype=np.float64)
    g_cs = np.zeros(n_probes, dtype=np.float64)
    max_rel = ctypes.c_double(0.0)
    max_abs = ctypes.c_double(0.0)
    c_bcfg = brink_cfg.to_c(solve_adjoint=True)

    rc = dll.cfd_solver_opt_verify_complex_step(
        nc, nf,
        owner.ctypes.data_as(_I64_P), nbr.ctypes.data_as(_I64_P),
        cc.ctypes.data_as(_DBL_P), cv.ctypes.data_as(_DBL_P),
        fc.ctypes.data_as(_DBL_P), fa.ctypes.data_as(_DBL_P),
        n_p, p_arr,
        xv.ctypes.data_as(_DBL_P),
        mask.ctypes.data_as(_I32_P) if mask is not None else ctypes.cast(0, _I32_P),
        ctypes.byref(helm_cfg), ctypes.byref(c_bcfg),
        n_probes, probes.ctypes.data_as(_I32_P),
        g_adj.ctypes.data_as(_DBL_P), g_cs.ctypes.data_as(_DBL_P),
        ctypes.byref(max_rel), ctypes.byref(max_abs),
    )
    _check_rc(dll, rc, "cfd_solver_opt_verify_complex_step")
    return {
        "grad_adj": g_adj,
        "grad_cs": g_cs,
        "max_rel_err": float(max_rel.value),
        "max_abs_err": float(max_abs.value),
    }


def _pack_face_csr(mesh: UnstructuredMesh) -> Tuple[np.ndarray, np.ndarray]:
    """Flattens `mesh.faces` into contiguous int64 CSR `(face_offsets, face_nodes)`."""
    nf = len(mesh.faces)
    offsets = np.zeros(nf + 1, dtype=np.int64)
    chunks: List[np.ndarray] = []
    pos = 0
    for f_idx, f_nodes in enumerate(mesh.faces):
        arr = np.asarray(f_nodes, dtype=np.int64).reshape(-1)
        pos += int(arr.size)
        offsets[f_idx + 1] = pos
        chunks.append(arr)
    nodes = np.concatenate(chunks) if chunks else np.zeros(0, dtype=np.int64)
    return np.ascontiguousarray(offsets, dtype=np.int64), np.ascontiguousarray(nodes, dtype=np.int64)


def native_shape_eval(
    mesh: UnstructuredMesh,
    verts_xyz: np.ndarray,
    patches: List[PatchBC],
    cfg: BrinkmanOptConfig,
    *,
    gamma_bar: Optional[np.ndarray] = None,
    u_init: Optional[np.ndarray] = None,
    p_init: Optional[np.ndarray] = None,
    t_init: Optional[np.ndarray] = None,
    solve_adjoint: bool = True,
    face_csr: Optional[Tuple[np.ndarray, np.ndarray]] = None,
) -> Dict[str, Any]:
    """Invokes `cfd_solver_opt_shape_eval` for coupled flow/CHT + exact `dJ/dverts`."""
    dll = get_solver_dll(strict_native=True)
    _bind_phase4(dll)
    nc = int(mesh.num_cells)
    nf = int(mesh.num_faces)
    owner = np.ascontiguousarray(mesh.owner, dtype=np.int64)
    nbr = np.ascontiguousarray(mesh.neighbour, dtype=np.int64)
    f_off, f_nod = face_csr if face_csr is not None else _pack_face_csr(mesh)
    verts = np.ascontiguousarray(verts_xyz, dtype=np.float64).reshape(-1, 3)
    n_verts = int(verts.shape[0])
    n_p, p_arr = _patches_c_array(patches)

    gb_arr = (
        np.ascontiguousarray(gamma_bar, dtype=np.float64)
        if gamma_bar is not None
        else None
    )
    u_io = (
        np.ascontiguousarray(u_init, dtype=np.float64).copy()
        if u_init is not None
        else np.zeros((nc, 3), dtype=np.float64)
    )
    p_io = (
        np.ascontiguousarray(p_init, dtype=np.float64).copy()
        if p_init is not None
        else np.zeros(nc, dtype=np.float64)
    )
    t_io = (
        np.ascontiguousarray(t_init, dtype=np.float64).copy()
        if t_init is not None
        else np.full(nc, cfg.t_ref, dtype=np.float64)
    )
    dJ_dverts = np.zeros((n_verts, 3), dtype=np.float64) if solve_adjoint else None
    min_vol = ctypes.c_double(0.0)
    c_cfg = cfg.to_c(solve_adjoint=solve_adjoint)
    rep = SolverOptReportC()

    null_d = ctypes.cast(0, _DBL_P)
    rc = dll.cfd_solver_opt_shape_eval(
        n_verts,
        verts.ctypes.data_as(_DBL_P),
        nc,
        nf,
        f_off.ctypes.data_as(_I64_P),
        f_nod.ctypes.data_as(_I64_P),
        owner.ctypes.data_as(_I64_P),
        nbr.ctypes.data_as(_I64_P),
        n_p,
        p_arr,
        gb_arr.ctypes.data_as(_DBL_P) if gb_arr is not None else null_d,
        ctypes.byref(c_cfg),
        u_io.ctypes.data_as(_DBL_P),
        p_io.ctypes.data_as(_DBL_P),
        t_io.ctypes.data_as(_DBL_P),
        dJ_dverts.ctypes.data_as(_DBL_P) if dJ_dverts is not None else null_d,
        ctypes.byref(min_vol),
        ctypes.byref(rep),
    )
    _check_rc(dll, rc, "cfd_solver_opt_shape_eval")
    return {
        "u": u_io,
        "p": p_io,
        "t": t_io,
        "dJ_dverts": dJ_dverts,
        "min_cell_vol": float(min_vol.value),
        "report": rep,
    }


def native_shape_verify_complex_step(
    mesh: UnstructuredMesh,
    verts_xyz: np.ndarray,
    patches: List[PatchBC],
    cfg: BrinkmanOptConfig,
    probe_dofs: np.ndarray,
    *,
    gamma_bar: Optional[np.ndarray] = None,
) -> Dict[str, Any]:
    """Invokes `cfd_solver_opt_shape_verify_complex_step` (h_cs = 1e-30)."""
    dll = get_solver_dll(strict_native=True)
    _bind_phase4(dll)
    nc = int(mesh.num_cells)
    nf = int(mesh.num_faces)
    owner = np.ascontiguousarray(mesh.owner, dtype=np.int64)
    nbr = np.ascontiguousarray(mesh.neighbour, dtype=np.int64)
    f_off, f_nod = _pack_face_csr(mesh)
    verts = np.ascontiguousarray(verts_xyz, dtype=np.float64).reshape(-1, 3)
    n_verts = int(verts.shape[0])
    n_p, p_arr = _patches_c_array(patches)
    gb_arr = (
        np.ascontiguousarray(gamma_bar, dtype=np.float64)
        if gamma_bar is not None
        else None
    )
    probes = np.ascontiguousarray(probe_dofs, dtype=np.int32)
    n_probes = int(probes.size)
    g_adj = np.zeros(n_probes, dtype=np.float64)
    g_cs = np.zeros(n_probes, dtype=np.float64)
    max_rel = ctypes.c_double(0.0)
    max_abs = ctypes.c_double(0.0)
    c_cfg = cfg.to_c(solve_adjoint=True)

    rc = dll.cfd_solver_opt_shape_verify_complex_step(
        n_verts,
        verts.ctypes.data_as(_DBL_P),
        nc,
        nf,
        f_off.ctypes.data_as(_I64_P),
        f_nod.ctypes.data_as(_I64_P),
        owner.ctypes.data_as(_I64_P),
        nbr.ctypes.data_as(_I64_P),
        n_p,
        p_arr,
        gb_arr.ctypes.data_as(_DBL_P) if gb_arr is not None else ctypes.cast(0, _DBL_P),
        ctypes.byref(c_cfg),
        n_probes,
        probes.ctypes.data_as(_I32_P),
        g_adj.ctypes.data_as(_DBL_P),
        g_cs.ctypes.data_as(_DBL_P),
        ctypes.byref(max_rel),
        ctypes.byref(max_abs),
    )
    _check_rc(dll, rc, "cfd_solver_opt_shape_verify_complex_step")
    return {
        "grad_adj": g_adj,
        "grad_cs": g_cs,
        "max_rel_err": float(max_rel.value),
        "max_abs_err": float(max_abs.value),
    }
