"""Phase 3F: Native 3D Solid-FVM, Partitioned IQN-ILS/RBF-ALE/DGCL, Eulerian Log-Conf FSI & Turbomachinery AMI/HB."""

from __future__ import annotations

import ctypes
from dataclasses import dataclass
from enum import IntEnum
import logging
from typing import Any, Dict, Optional, Sequence

import numpy as np

from backend.meshing.models import UnstructuredMesh
from backend.solver.native_driver import SolverReportC, get_solver_dll

_LOGGER = logging.getLogger(__name__)
SOLVER_SOLID_CONFIG_BYTES = 80
SOLVER_FSI_CONFIG_BYTES = 80


class SolidMaterialModel(IntEnum):
    """Constitutive material law for 3D cell-centered Solid-FVM."""

    LINEAR_ELASTIC = 0
    SVK = 1
    NEO_HOOKEAN = 2


class SolidTransientMode(IntEnum):
    """Time integration mode for Solid-FVM."""

    STEADY = 0
    NEWMARK_BETA = 1


class FsiCouplingMode(IntEnum):
    """FSI coupling and Eulerian conformation update mode."""

    AITKEN = 0
    IQN_ILS = 1
    EULERIAN_LOGCONF = 2


class SolverSolidConfigC(ctypes.Structure):
    """C-ABI layout for SolverSolidConfigC (80 bytes)."""

    _fields_ = [
        ("material_model", ctypes.c_int32),
        ("transient_mode", ctypes.c_int32),
        ("max_newton_iters", ctypes.c_int32),
        ("max_linear_iters", ctypes.c_int32),
        ("young_modulus", ctypes.c_double),
        ("poisson_ratio", ctypes.c_double),
        ("rho_solid", ctypes.c_double),
        ("alpha_thermal", ctypes.c_double),
        ("t_ref", ctypes.c_double),
        ("rhie_chow_alpha", ctypes.c_double),
        ("dt", ctypes.c_double),
        ("tol_rel", ctypes.c_double),
    ]


class SolverFsiConfigC(ctypes.Structure):
    """C-ABI layout for SolverFsiConfigC (80 bytes)."""

    _fields_ = [
        ("coupling_mode", ctypes.c_int32),
        ("max_fsi_iters", ctypes.c_int32),
        ("q_reuse", ctypes.c_int32),
        ("pad0", ctypes.c_int32),
        ("omega_init", ctypes.c_double),
        ("qr_tol", ctypes.c_double),
        ("rbf_radius", ctypes.c_double),
        ("ale_eps", ctypes.c_double),
        ("dt", ctypes.c_double),
        ("shear_modulus", ctypes.c_double),
        ("tol_rel", ctypes.c_double),
        ("pad1", ctypes.c_double),
    ]


@dataclass
class SolidConfig:
    """Configuration for 3D cell-centered Solid-FVM solves."""

    material_model: SolidMaterialModel = SolidMaterialModel.LINEAR_ELASTIC
    transient_mode: SolidTransientMode = SolidTransientMode.STEADY
    max_newton_iters: int = 25
    max_linear_iters: int = 1000
    young_modulus: float = 200e9
    poisson_ratio: float = 0.3
    rho_solid: float = 7850.0
    alpha_thermal: float = 1.2e-5
    t_ref: float = 300.0
    rhie_chow_alpha: float = 0.5
    dt: float = 1e-3
    tol_rel: float = 1e-10

    def to_c(self) -> SolverSolidConfigC:
        """Converts this configuration to its C-ABI struct representation."""
        return SolverSolidConfigC(
            material_model=int(self.material_model),
            transient_mode=int(self.transient_mode),
            max_newton_iters=int(self.max_newton_iters),
            max_linear_iters=int(self.max_linear_iters),
            young_modulus=float(self.young_modulus),
            poisson_ratio=float(self.poisson_ratio),
            rho_solid=float(self.rho_solid),
            alpha_thermal=float(self.alpha_thermal),
            t_ref=float(self.t_ref),
            rhie_chow_alpha=float(self.rhie_chow_alpha),
            dt=float(self.dt),
            tol_rel=float(self.tol_rel),
        )


@dataclass
class FsiConfig:
    """Configuration for partitioned IQN-ILS/RBF-ALE and Eulerian log-conformation FSI."""

    coupling_mode: FsiCouplingMode = FsiCouplingMode.IQN_ILS
    max_fsi_iters: int = 25
    q_reuse: int = 4
    omega_init: float = 0.1
    qr_tol: float = 1e-10
    rbf_radius: float = 0.5
    ale_eps: float = 0.05
    dt: float = 1e-3
    shear_modulus: float = 1e4
    tol_rel: float = 1e-10

    def to_c(self) -> SolverFsiConfigC:
        """Converts this configuration to its C-ABI struct representation."""
        return SolverFsiConfigC(
            coupling_mode=int(self.coupling_mode),
            max_fsi_iters=int(self.max_fsi_iters),
            q_reuse=int(self.q_reuse),
            pad0=0,
            omega_init=float(self.omega_init),
            qr_tol=float(self.qr_tol),
            rbf_radius=float(self.rbf_radius),
            ale_eps=float(self.ale_eps),
            dt=float(self.dt),
            shear_modulus=float(self.shear_modulus),
            tol_rel=float(self.tol_rel),
            pad1=0.0,
        )


def _dbl_ptr(arr: Optional[np.ndarray]) -> Any:
    dbl_p = ctypes.POINTER(ctypes.c_double)
    return arr.ctypes.data_as(dbl_p) if arr is not None else ctypes.cast(0, dbl_p)


def _i32_ptr(arr: Optional[np.ndarray]) -> Any:
    i32_p = ctypes.POINTER(ctypes.c_int32)
    return arr.ctypes.data_as(i32_p) if arr is not None else ctypes.cast(0, i32_p)


def _bind_phase3f(dll: ctypes.CDLL) -> None:
    if getattr(dll, "_phase3f_bound", False):
        return
    dbl_p = ctypes.POINTER(ctypes.c_double)
    i64_p = ctypes.POINTER(ctypes.c_int64)
    i32_p = ctypes.POINTER(ctypes.c_int32)

    dll.cfd_solver_run_solid_fvm.argtypes = [
        ctypes.c_int64, ctypes.c_int64, i64_p, i64_p,
        dbl_p, dbl_p, dbl_p, dbl_p, i32_p, dbl_p, dbl_p,
        dbl_p, dbl_p, dbl_p, dbl_p,
        ctypes.POINTER(SolverSolidConfigC), ctypes.POINTER(SolverReportC),
    ]
    dll.cfd_solver_run_solid_fvm.restype = ctypes.c_int32

    dll.cfd_solver_run_fsi_ale_step.argtypes = [
        ctypes.c_int32, ctypes.c_int32,
        dbl_p, dbl_p, dbl_p, dbl_p, dbl_p, dbl_p,
        ctypes.c_int32, i32_p, i32_p, i32_p, dbl_p, dbl_p, dbl_p, dbl_p, dbl_p,
        ctypes.c_int32, dbl_p, dbl_p, ctypes.c_int32, dbl_p, dbl_p, dbl_p,
        ctypes.POINTER(SolverFsiConfigC), dbl_p,
    ]
    dll.cfd_solver_run_fsi_ale_step.restype = ctypes.c_int32

    dll.cfd_solver_step_eulerian_fsi_logconf.argtypes = [
        ctypes.c_int64, dbl_p, i32_p, dbl_p, dbl_p, dbl_p,
        ctypes.POINTER(SolverFsiConfigC), dbl_p,
    ]
    dll.cfd_solver_step_eulerian_fsi_logconf.restype = ctypes.c_int32

    dll.cfd_solver_eval_turbomachinery_ami_hb.argtypes = [
        dbl_p, ctypes.c_double, dbl_p,
        ctypes.c_int32, dbl_p, dbl_p, ctypes.c_int32, dbl_p, dbl_p, dbl_p,
        ctypes.c_int32, ctypes.c_double, dbl_p,
    ]
    dll.cfd_solver_eval_turbomachinery_ami_hb.restype = ctypes.c_int32
    dll._phase3f_bound = True


class SolidFsiSolver:
    """High-level wrapper for Phase 3F Solid-FVM, FSI-ALE, Eulerian FSI, and Turbomachinery AMI/HB."""

    def __init__(self) -> None:
        self._dll = get_solver_dll(strict_native=True)
        _bind_phase3f(self._dll)

    def solve_solid_fvm(
        self,
        mesh: UnstructuredMesh,
        config: SolidConfig,
        *,
        bc_type_face: np.ndarray,
        bc_val_face: np.ndarray,
        t_cell: Optional[np.ndarray] = None,
        u_init: Optional[np.ndarray] = None,
        v_init: Optional[np.ndarray] = None,
        a_init: Optional[np.ndarray] = None,
    ) -> Dict[str, Any]:
        """Solves 3D cell-centered thermo-elastic or finite-strain hyperelastic Solid-FVM.

        Args:
            mesh: Unstructured 3D mesh in SI metres.
            config: Solid-FVM solver configuration.
            bc_type_face: Per-face BC type [n_faces] (0=traction, 1=Dirichlet, 2=Householder symmetry, 3=pressure, 4=empty 2D plane strain).
            bc_val_face: Per-face BC values [n_faces, 3].
            t_cell: Optional cell temperatures [n_cells] in Kelvin.
            u_init: Optional initial displacement [n_cells, 3].
            v_init: Optional initial velocity [n_cells, 3] for Newmark-beta.
            a_init: Optional initial acceleration [n_cells, 3] for Newmark-beta.

        Returns:
            Dict containing displacement `u`, `v`, `a`, symmetric stress `sigma`, and `report`.

        Raises:
            RuntimeError: If the native C-ABI call returns a non-zero status.
        """
        nc = int(mesh.num_cells)
        nf = int(mesh.num_faces)
        owner = np.ascontiguousarray(mesh.owner, dtype=np.int64)
        neighbour = np.ascontiguousarray(mesh.neighbour, dtype=np.int64)
        cc = np.ascontiguousarray(mesh.cell_centres, dtype=np.float64)
        cv = np.ascontiguousarray(mesh.cell_volumes, dtype=np.float64)
        fc = np.ascontiguousarray(mesh.face_centres, dtype=np.float64)
        fa = np.ascontiguousarray(mesh.face_areas, dtype=np.float64)
        bct = np.ascontiguousarray(bc_type_face, dtype=np.int32)
        bcv = np.ascontiguousarray(bc_val_face, dtype=np.float64).reshape(nf, 3)
        tc = np.ascontiguousarray(t_cell, dtype=np.float64) if t_cell is not None else None

        u_io = np.ascontiguousarray(u_init, dtype=np.float64).copy() if u_init is not None else np.zeros((nc, 3))
        v_io = np.ascontiguousarray(v_init, dtype=np.float64).copy() if v_init is not None else None
        a_io = np.ascontiguousarray(a_init, dtype=np.float64).copy() if a_init is not None else None
        sigma_out = np.zeros((nc, 6), dtype=np.float64)
        c_cfg = config.to_c()
        rep = SolverReportC()

        rc = self._dll.cfd_solver_run_solid_fvm(
            nc, nf,
            owner.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
            neighbour.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
            _dbl_ptr(cc), _dbl_ptr(cv), _dbl_ptr(fc), _dbl_ptr(fa),
            _i32_ptr(bct), _dbl_ptr(bcv), _dbl_ptr(tc),
            _dbl_ptr(u_io), _dbl_ptr(v_io), _dbl_ptr(a_io), _dbl_ptr(sigma_out),
            ctypes.byref(c_cfg), ctypes.byref(rep),
        )
        if rc != 0:
            _LOGGER.error("cfd_solver_run_solid_fvm failed with rc=%d", rc)
            raise RuntimeError(f"cfd_solver_run_solid_fvm failed with rc={rc}")
        return {"u": u_io, "v": v_io, "a": a_io, "sigma": sigma_out, "report": rep}

    def run_fsi_ale_step(
        self,
        config: FsiConfig,
        *,
        solid_pts: Optional[np.ndarray] = None,
        fluid_pts: Optional[np.ndarray] = None,
        u_solid: Optional[np.ndarray] = None,
        f_fluid: Optional[np.ndarray] = None,
        tri_nodes: Optional[np.ndarray] = None,
        pts_old: Optional[np.ndarray] = None,
        pts_new: Optional[np.ndarray] = None,
        dV_prev: Optional[np.ndarray] = None,
        iqn_x_in: Optional[np.ndarray] = None,
        iqn_r_in: Optional[np.ndarray] = None,
        iqn_v_hist: Optional[np.ndarray] = None,
        iqn_w_hist: Optional[np.ndarray] = None,
    ) -> Dict[str, Any]:
        """Executes dual-conservative RBF transfer, 3D Simpson-BDF2-DGCL, and IQN-ILS/Aitken update.

        Args:
            config: FSI coupling configuration.
            solid_pts: Solid interface coordinates [n_solid, 3].
            fluid_pts: Fluid interface coordinates [n_fluid, 3].
            u_solid: Solid displacements [n_solid, 3].
            f_fluid: Fluid nodal forces [n_fluid, 3].
            tri_nodes: Triangle vertex indices [n_tri, 3].
            pts_old: Mesh vertex coordinates at step n [n_pts, 3].
            pts_new: Mesh vertex coordinates at step n+1 [n_pts, 3].
            dV_prev: Previous step triangle swept volumes [n_tri].
            iqn_x_in: Current interface iterate [n_dof].
            iqn_r_in: Current FSI residual r = x_tilde - x [n_dof].
            iqn_v_hist: Delta-r history matrix [n_hist, n_dof] (newest first).
            iqn_w_hist: Delta-x_tilde history matrix [n_hist, n_dof] (newest first).

        Returns:
            Dict with `u_fluid`, `f_solid`, `dV_curr`, `vdot_bdf2`, `iqn_x_next`, and conservation `metrics`.

        Raises:
            RuntimeError: If the native C-ABI call returns a non-zero status.
        """
        sp = np.ascontiguousarray(solid_pts, dtype=np.float64).reshape(-1, 3) if solid_pts is not None else None
        fp = np.ascontiguousarray(fluid_pts, dtype=np.float64).reshape(-1, 3) if fluid_pts is not None else None
        us = np.ascontiguousarray(u_solid, dtype=np.float64).reshape(-1, 3) if u_solid is not None else None
        ff = np.ascontiguousarray(f_fluid, dtype=np.float64).reshape(-1, 3) if f_fluid is not None else None
        ns = int(sp.shape[0]) if sp is not None else 0
        nf = int(fp.shape[0]) if fp is not None else 0
        u_fluid_out = np.zeros((nf, 3), dtype=np.float64) if nf > 0 else None
        f_solid_out = np.zeros((ns, 3), dtype=np.float64) if ns > 0 else None

        n_tri = int(tri_nodes.shape[0]) if tri_nodes is not None else 0
        t0 = np.ascontiguousarray(tri_nodes[:, 0], dtype=np.int32) if tri_nodes is not None else None
        t1 = np.ascontiguousarray(tri_nodes[:, 1], dtype=np.int32) if tri_nodes is not None else None
        t2 = np.ascontiguousarray(tri_nodes[:, 2], dtype=np.int32) if tri_nodes is not None else None
        po = np.ascontiguousarray(pts_old, dtype=np.float64).reshape(-1, 3) if pts_old is not None else None
        pn = np.ascontiguousarray(pts_new, dtype=np.float64).reshape(-1, 3) if pts_new is not None else None
        dvp = np.ascontiguousarray(dV_prev, dtype=np.float64) if dV_prev is not None else None
        dvc = np.zeros(n_tri, dtype=np.float64) if n_tri > 0 else None
        vdot = np.zeros(n_tri, dtype=np.float64) if n_tri > 0 else None

        xi = np.ascontiguousarray(iqn_x_in, dtype=np.float64) if iqn_x_in is not None else None
        ri = np.ascontiguousarray(iqn_r_in, dtype=np.float64) if iqn_r_in is not None else None
        ndof = int(xi.shape[0]) if xi is not None else 0
        vh = np.ascontiguousarray(iqn_v_hist, dtype=np.float64) if iqn_v_hist is not None else None
        wh = np.ascontiguousarray(iqn_w_hist, dtype=np.float64) if iqn_w_hist is not None else None
        nhist = int(vh.shape[0]) if vh is not None else 0
        x_next = np.zeros(ndof, dtype=np.float64) if ndof > 0 else None

        metrics = np.zeros(4, dtype=np.float64)
        c_cfg = config.to_c()

        rc = self._dll.cfd_solver_run_fsi_ale_step(
            nf, ns, _dbl_ptr(sp), _dbl_ptr(fp), _dbl_ptr(us), _dbl_ptr(ff),
            _dbl_ptr(u_fluid_out), _dbl_ptr(f_solid_out),
            n_tri, _i32_ptr(t0), _i32_ptr(t1), _i32_ptr(t2),
            _dbl_ptr(po), _dbl_ptr(pn), _dbl_ptr(dvp), _dbl_ptr(dvc), _dbl_ptr(vdot),
            ndof, _dbl_ptr(xi), _dbl_ptr(ri), nhist, _dbl_ptr(vh), _dbl_ptr(wh), _dbl_ptr(x_next),
            ctypes.byref(c_cfg), _dbl_ptr(metrics),
        )
        if rc != 0:
            _LOGGER.error("cfd_solver_run_fsi_ale_step failed with rc=%d", rc)
            raise RuntimeError(f"cfd_solver_run_fsi_ale_step failed with rc={rc}")
        return {
            "u_fluid": u_fluid_out,
            "f_solid": f_solid_out,
            "dV_curr": dvc,
            "vdot_bdf2": vdot,
            "iqn_x_next": x_next,
            "metrics": {
                "rbf_force_err": float(metrics[0]),
                "rbf_work_err": float(metrics[1]),
                "total_dV_curr": float(metrics[2]),
                "iqn_rank": int(round(float(metrics[3]))),
            },
        }

    def step_eulerian_logconf(
        self,
        grad_u_cell: np.ndarray,
        solid_mask: np.ndarray,
        psi_in: np.ndarray,
        config: FsiConfig,
    ) -> Dict[str, Any]:
        """Advances Eulerian SPD log-conformation Psi = ln(B) with exact fluid reset.

        Args:
            grad_u_cell: Cell velocity gradients [n_cells, 3, 3] or [n_cells, 9].
            solid_mask: Per-cell mask [n_cells] (1 = solid, 0 = fluid).
            psi_in: Initial symmetric log-conformation [n_cells, 6] (xx, yy, zz, xy, xz, yz).
            config: FSI configuration providing `dt` and `shear_modulus`.

        Returns:
            Dict with updated `psi`, SPD `b`, Neo-Hookean `tau`, and scalar `min_eig_b`.

        Raises:
            RuntimeError: If the native C-ABI call returns a non-zero status.
        """
        gu = np.ascontiguousarray(grad_u_cell, dtype=np.float64).reshape(-1, 9)
        nc = int(gu.shape[0])
        mask = np.ascontiguousarray(solid_mask, dtype=np.int32).reshape(nc)
        psi_io = np.ascontiguousarray(psi_in, dtype=np.float64).reshape(nc, 6).copy()
        b_out = np.zeros((nc, 6), dtype=np.float64)
        tau_out = np.zeros((nc, 6), dtype=np.float64)
        min_eig = ctypes.c_double(0.0)
        c_cfg = config.to_c()

        rc = self._dll.cfd_solver_step_eulerian_fsi_logconf(
            nc, _dbl_ptr(gu), _i32_ptr(mask),
            _dbl_ptr(psi_io), _dbl_ptr(b_out), _dbl_ptr(tau_out),
            ctypes.byref(c_cfg), ctypes.byref(min_eig),
        )
        if rc != 0:
            _LOGGER.error("cfd_solver_step_eulerian_fsi_logconf failed with rc=%d", rc)
            raise RuntimeError(f"cfd_solver_step_eulerian_fsi_logconf failed with rc={rc}")
        return {"psi": psi_io, "b": b_out, "tau": tau_out, "min_eig_b": float(min_eig.value)}

    def eval_turbomachinery_ami_hb(
        self,
        *,
        omega_axis: Optional[Sequence[float]] = None,
        theta_rad: float = 0.0,
        rotor_theta0: Optional[np.ndarray] = None,
        rotor_theta1: Optional[np.ndarray] = None,
        stator_theta0: Optional[np.ndarray] = None,
        stator_theta1: Optional[np.ndarray] = None,
        n_harmonics: int = 0,
        hb_omega: float = 0.0,
    ) -> Dict[str, Any]:
        """Evaluates 4x4 Rodrigues rotation, 2*pi-periodic AMI weights, and skew-symmetric HB matrix.

        Args:
            omega_axis: 3-component rotation axis (normalized internally).
            theta_rad: Rotation angle in radians.
            rotor_theta0: Rotor angular interval starts [n_rotor].
            rotor_theta1: Rotor angular interval ends [n_rotor].
            stator_theta0: Stator angular interval starts [n_stator].
            stator_theta1: Stator angular interval ends [n_stator].
            n_harmonics: Number of harmonics N_H (produces N_T = 2*N_H + 1 matrix).
            hb_omega: Fundamental angular frequency [rad/s].

        Returns:
            Dict containing optional `t_nb_4x4`, `ami_weights`, and `hb_e_mat`.

        Raises:
            RuntimeError: If the native C-ABI call returns a non-zero status.
        """
        axis_a = np.ascontiguousarray(omega_axis, dtype=np.float64).reshape(3) if omega_axis is not None else None
        t_nb = np.zeros((4, 4), dtype=np.float64) if axis_a is not None else None

        r0 = np.ascontiguousarray(rotor_theta0, dtype=np.float64) if rotor_theta0 is not None else None
        r1 = np.ascontiguousarray(rotor_theta1, dtype=np.float64) if rotor_theta1 is not None else None
        s0 = np.ascontiguousarray(stator_theta0, dtype=np.float64) if stator_theta0 is not None else None
        s1 = np.ascontiguousarray(stator_theta1, dtype=np.float64) if stator_theta1 is not None else None
        nr = int(r0.shape[0]) if r0 is not None else 0
        ns = int(s0.shape[0]) if s0 is not None else 0
        ami_w = np.zeros((nr, ns), dtype=np.float64) if (nr > 0 and ns > 0) else None

        nt = 2 * int(n_harmonics) + 1 if n_harmonics > 0 else 0
        hb_e = np.zeros((nt, nt), dtype=np.float64) if nt > 0 else None

        rc = self._dll.cfd_solver_eval_turbomachinery_ami_hb(
            _dbl_ptr(axis_a), float(theta_rad), _dbl_ptr(t_nb),
            nr, _dbl_ptr(r0), _dbl_ptr(r1), ns, _dbl_ptr(s0), _dbl_ptr(s1), _dbl_ptr(ami_w),
            int(n_harmonics), float(hb_omega), _dbl_ptr(hb_e),
        )
        if rc != 0:
            _LOGGER.error("cfd_solver_eval_turbomachinery_ami_hb failed with rc=%d", rc)
            raise RuntimeError(f"cfd_solver_eval_turbomachinery_ami_hb failed with rc={rc}")
        return {"t_nb_4x4": t_nb, "ami_weights": ami_w, "hb_e_mat": hb_e}
