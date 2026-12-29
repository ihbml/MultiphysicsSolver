"""Phase 3F: Native 3D Solid-FVM, Partitioned IQN-ILS/RBF-ALE/DGCL, Eulerian Log-Conf FSI & Turbomachinery AMI/HB."""

from __future__ import annotations

import ctypes
from dataclasses import dataclass
from enum import IntEnum
import logging
from typing import Any, Callable, Dict, List, Optional, Sequence

import numpy as np

from backend.meshing.models import UnstructuredMesh
from backend.solver.native_driver import (
    SolverConfigC,
    SolverPatchBcC,
    SolverReportC,
    get_solver_dll,
)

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

    if hasattr(dll, "cfd_solver_run_fsi_2way_step"):
        dll.cfd_solver_run_fsi_2way_step.argtypes = [
            ctypes.c_int64, ctypes.c_int64, ctypes.c_int64, i64_p, i64_p, i64_p, i64_p,
            dbl_p, dbl_p, dbl_p, i32_p, ctypes.c_int32, ctypes.POINTER(SolverPatchBcC), i32_p,
            dbl_p, dbl_p, dbl_p, dbl_p, dbl_p, dbl_p, dbl_p, dbl_p, dbl_p,
            ctypes.c_int64, ctypes.c_int64, i64_p, i64_p, dbl_p, dbl_p, dbl_p, dbl_p,
            i32_p, dbl_p, ctypes.c_int32, i64_p, dbl_p, dbl_p, dbl_p, dbl_p,
            ctypes.c_int32, ctypes.c_int32,
            ctypes.POINTER(SolverConfigC), ctypes.POINTER(SolverSolidConfigC),
            ctypes.POINTER(SolverFsiConfigC), dbl_p, ctypes.POINTER(SolverReportC),
        ]
        dll.cfd_solver_run_fsi_2way_step.restype = ctypes.c_int32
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

    def run_fsi_2way_step(
        self,
        *,
        f_owner: np.ndarray,
        f_neighbour: np.ndarray,
        f_face_pts_off: np.ndarray,
        f_face_pts: np.ndarray,
        f_pts_ref: np.ndarray,
        f_pts_curr: np.ndarray,
        f_pt_bc_type: np.ndarray,
        f_patches: Sequence[SolverPatchBcC],
        f_u: np.ndarray,
        f_p: np.ndarray,
        flow_cfg: SolverConfigC,
        fsi_cfg: FsiConfig,
        f_face_patch: Optional[np.ndarray] = None,
        f_pts_prev: Optional[np.ndarray] = None,
        f_u_old: Optional[np.ndarray] = None,
        f_vol_old: Optional[np.ndarray] = None,
        f_dV_prev: Optional[np.ndarray] = None,
        f_phi_fluid: Optional[np.ndarray] = None,
        solid_mesh: Optional[UnstructuredMesh] = None,
        solid_cfg: Optional[SolidConfig] = None,
        s_bc_type_face: Optional[np.ndarray] = None,
        s_bc_val_face: Optional[np.ndarray] = None,
        s_fsi_face_ids: Optional[np.ndarray] = None,
        s_u: Optional[np.ndarray] = None,
        s_v: Optional[np.ndarray] = None,
        s_a: Optional[np.ndarray] = None,
        step_index: int = 0,
        fsi_patch_id: int = -1,
    ) -> Dict[str, Any]:
        """Executes one coupled native 2-way ALE-FSI step (or fluid-only ALE step when solid_mesh is None).

        Raises:
            RuntimeError: If the native C-ABI call fails or returns CFD_SOLVER_DIVERGED (-25).
        """
        i64_p = ctypes.POINTER(ctypes.c_int64)
        fo = np.ascontiguousarray(f_owner, dtype=np.int64)
        fn = np.ascontiguousarray(f_neighbour, dtype=np.int64)
        fpo = np.ascontiguousarray(f_face_pts_off, dtype=np.int64)
        fp_idx = np.ascontiguousarray(f_face_pts, dtype=np.int64)
        nfc = int(f_u.shape[0])
        nff = int(fo.shape[0])
        nfp = int(f_pts_ref.shape[0])
        pts_ref = np.ascontiguousarray(f_pts_ref, dtype=np.float64).reshape(nfp, 3)
        pts_prev = np.ascontiguousarray(f_pts_prev, dtype=np.float64).reshape(nfp, 3) if f_pts_prev is not None else None
        pts_curr = np.ascontiguousarray(f_pts_curr, dtype=np.float64).reshape(nfp, 3).copy()
        pt_bc = np.ascontiguousarray(f_pt_bc_type, dtype=np.int32).reshape(nfp)
        fpatch = np.ascontiguousarray(f_face_patch, dtype=np.int32).reshape(nff) if f_face_patch is not None else None
        n_patches = len(f_patches)
        c_patches = (SolverPatchBcC * n_patches)(*f_patches) if n_patches > 0 else ctypes.cast(0, ctypes.POINTER(SolverPatchBcC))

        u_old = np.ascontiguousarray(f_u_old, dtype=np.float64).reshape(nfc, 3) if f_u_old is not None else None
        v_old = np.ascontiguousarray(f_vol_old, dtype=np.float64).reshape(nfc) if f_vol_old is not None else None
        dv_prev = np.ascontiguousarray(f_dV_prev, dtype=np.float64).reshape(nff) if f_dV_prev is not None else None
        u_io = np.ascontiguousarray(f_u, dtype=np.float64).reshape(nfc, 3).copy()
        p_io = np.ascontiguousarray(f_p, dtype=np.float64).reshape(nfc).copy()
        vol_out = np.zeros(nfc, dtype=np.float64)
        dv_out = np.zeros(nff, dtype=np.float64)
        phi_f_io = np.ascontiguousarray(f_phi_fluid, dtype=np.float64).reshape(nff).copy() if f_phi_fluid is not None else np.zeros(nff, dtype=np.float64)
        phi_m_out = np.zeros(nff, dtype=np.float64)

        null_i64 = ctypes.cast(0, i64_p)
        null_sc = ctypes.cast(0, ctypes.POINTER(SolverSolidConfigC))
        s_sig_out: Optional[np.ndarray] = None
        if solid_mesh is not None and solid_cfg is not None:
            nsc = int(solid_mesh.num_cells)
            nsf = int(solid_mesh.num_faces)
            so = np.ascontiguousarray(solid_mesh.owner, dtype=np.int64)
            sn = np.ascontiguousarray(solid_mesh.neighbour, dtype=np.int64)
            scc = np.ascontiguousarray(solid_mesh.cell_centres, dtype=np.float64)
            scv = np.ascontiguousarray(solid_mesh.cell_volumes, dtype=np.float64)
            sfc = np.ascontiguousarray(solid_mesh.face_centres, dtype=np.float64)
            sfa = np.ascontiguousarray(solid_mesh.face_areas, dtype=np.float64)
            sbct = np.ascontiguousarray(s_bc_type_face, dtype=np.int32).reshape(nsf)
            sbcv = np.ascontiguousarray(s_bc_val_face, dtype=np.float64).reshape(nsf, 3)
            s_ids = np.ascontiguousarray(s_fsi_face_ids, dtype=np.int64)
            nsi = int(s_ids.shape[0])
            s_u_io = np.ascontiguousarray(s_u, dtype=np.float64).reshape(nsc, 3).copy() if s_u is not None else np.zeros((nsc, 3), dtype=np.float64)
            s_v_io = np.ascontiguousarray(s_v, dtype=np.float64).reshape(nsc, 3).copy() if s_v is not None else None
            s_a_io = np.ascontiguousarray(s_a, dtype=np.float64).reshape(nsc, 3).copy() if s_a is not None else None
            s_sig_out = np.zeros((nsc, 6), dtype=np.float64)
            c_scfg = solid_cfg.to_c()
            s_cfg_ptr = ctypes.byref(c_scfg)
            so_p, sn_p, sids_p = so.ctypes.data_as(i64_p), sn.ctypes.data_as(i64_p), s_ids.ctypes.data_as(i64_p)
        else:
            nsc, nsf, nsi = 0, 0, 0
            scc = scv = sfc = sfa = sbct = sbcv = s_u_io = s_v_io = s_a_io = None
            so_p = sn_p = sids_p = null_i64
            s_cfg_ptr = null_sc

        c_fcfg = fsi_cfg.to_c()
        metrics = np.zeros(10, dtype=np.float64)
        rep = SolverReportC()
        rc = self._dll.cfd_solver_run_fsi_2way_step(
            nfc, nff, nfp, fo.ctypes.data_as(i64_p), fn.ctypes.data_as(i64_p),
            fpo.ctypes.data_as(i64_p), fp_idx.ctypes.data_as(i64_p),
            _dbl_ptr(pts_ref), _dbl_ptr(pts_prev), _dbl_ptr(pts_curr),
            _i32_ptr(fpatch), n_patches, c_patches, _i32_ptr(pt_bc),
            _dbl_ptr(u_old), _dbl_ptr(v_old), _dbl_ptr(dv_prev),
            _dbl_ptr(u_io), _dbl_ptr(p_io), _dbl_ptr(vol_out), _dbl_ptr(dv_out),
            _dbl_ptr(phi_f_io), _dbl_ptr(phi_m_out),
            nsc, nsf, so_p, sn_p, _dbl_ptr(scc), _dbl_ptr(scv), _dbl_ptr(sfc), _dbl_ptr(sfa),
            _i32_ptr(sbct), _dbl_ptr(sbcv), nsi, sids_p,
            _dbl_ptr(s_u_io), _dbl_ptr(s_v_io), _dbl_ptr(s_a_io), _dbl_ptr(s_sig_out),
            int(step_index), int(fsi_patch_id),
            ctypes.byref(flow_cfg), s_cfg_ptr, ctypes.byref(c_fcfg),
            _dbl_ptr(metrics), ctypes.byref(rep),
        )
        if rc != 0:
            _LOGGER.error("cfd_solver_run_fsi_2way_step failed with rc=%d", rc)
            raise RuntimeError(f"cfd_solver_run_fsi_2way_step failed with rc={rc}")
        return {
            "f_pts": pts_curr,
            "f_u": u_io,
            "f_p": p_io,
            "f_vol": vol_out,
            "f_dV": dv_out,
            "f_phi_fluid": phi_f_io,
            "f_phi_mesh": phi_m_out,
            "s_u": s_u_io,
            "s_v": s_v_io,
            "s_a": s_a_io,
            "s_sigma": s_sig_out,
            "report": rep,
            "metrics": {
                "dgcl_err": float(metrics[0]),
                "min_cell_vol": float(metrics[1]),
                "fsi_rel_res": float(metrics[2]),
                "omega_final": float(metrics[3]),
                "fd_gamma": float(metrics[4]),
                "fl_gamma": float(metrics[5]),
                "rbf_force_err": float(metrics[6]),
                "rbf_work_err": float(metrics[7]),
                "u_max": float(metrics[8]),
                "max_div_fluid": float(metrics[9]),
            },
        }

    def run_fsi_2way_transient(
        self,
        *,
        n_steps: int,
        f_owner: np.ndarray,
        f_neighbour: np.ndarray,
        f_face_pts_off: np.ndarray,
        f_face_pts: np.ndarray,
        f_pts_ref: np.ndarray,
        f_pt_bc_type: np.ndarray,
        patches_fn: Callable[[float], Sequence[SolverPatchBcC]],
        f_u_init: np.ndarray,
        f_p_init: np.ndarray,
        flow_cfg: SolverConfigC,
        solid_mesh: UnstructuredMesh,
        solid_cfg: SolidConfig,
        fsi_cfg: FsiConfig,
        s_bc_type_face: np.ndarray,
        s_bc_val_face: np.ndarray,
        s_fsi_face_ids: np.ndarray,
        f_face_patch: Optional[np.ndarray] = None,
        fsi_patch_id: int = -1,
    ) -> Dict[str, Any]:
        """Advances n_steps of strongly coupled BDF1/BDF2 2-way ALE-FSI with exact DGCL and Aitken."""
        dt = float(flow_cfg.dt)
        nsc = int(solid_mesh.num_cells)
        pts_curr = np.ascontiguousarray(f_pts_ref, dtype=np.float64).copy()
        pts_prev: Optional[np.ndarray] = None
        f_u = np.ascontiguousarray(f_u_init, dtype=np.float64).copy()
        f_p = np.ascontiguousarray(f_p_init, dtype=np.float64).copy()
        fo_arr = np.ascontiguousarray(f_owner, dtype=np.int64)
        fn_arr = np.ascontiguousarray(f_neighbour, dtype=np.int64)
        int_mask = fn_arr >= 0
        f_u_old: Optional[np.ndarray] = None
        f_vol_prev: Optional[np.ndarray] = None
        f_vol_old: Optional[np.ndarray] = None
        f_dv_prev: Optional[np.ndarray] = None
        f_phi_fluid: Optional[np.ndarray] = None
        s_u = np.zeros((nsc, 3), dtype=np.float64)
        s_v = np.zeros((nsc, 3), dtype=np.float64)
        s_a = np.zeros((nsc, 3), dtype=np.float64)
        history: List[Dict[str, Any]] = []
        for step in range(int(n_steps)):
            t_np1 = (step + 1) * dt
            res = self.run_fsi_2way_step(
                f_owner=fo_arr, f_neighbour=fn_arr,
                f_face_pts_off=f_face_pts_off, f_face_pts=f_face_pts,
                f_pts_ref=f_pts_ref, f_pts_prev=pts_prev, f_pts_curr=pts_curr,
                f_pt_bc_type=f_pt_bc_type, f_patches=patches_fn(t_np1),
                f_face_patch=f_face_patch,
                f_u=f_u, f_p=f_p, f_u_old=f_u_old, f_vol_old=f_vol_old,
                f_dV_prev=f_dv_prev, f_phi_fluid=f_phi_fluid,
                flow_cfg=flow_cfg, solid_mesh=solid_mesh, solid_cfg=solid_cfg, fsi_cfg=fsi_cfg,
                s_bc_type_face=s_bc_type_face, s_bc_val_face=s_bc_val_face,
                s_fsi_face_ids=s_fsi_face_ids, s_u=s_u, s_v=s_v, s_a=s_a,
                step_index=step, fsi_patch_id=fsi_patch_id,
            )
            pts_prev = pts_curr
            pts_curr = res["f_pts"]
            f_u_old = f_u
            f_u = res["f_u"]
            f_p = res["f_p"]
            f_dv_prev = res["f_dV"]
            if step == 0 and dt > 0.0:
                v0 = res["f_vol"].copy()
                np.add.at(v0, fo_arr, -f_dv_prev)
                if np.any(int_mask):
                    np.add.at(v0, fn_arr[int_mask], f_dv_prev[int_mask])
                f_vol_old = v0
            else:
                f_vol_old = f_vol_prev
            f_vol_prev = res["f_vol"]
            f_phi_fluid = res["f_phi_fluid"]
            s_u = res["s_u"]
            s_v = res["s_v"]
            s_a = res["s_a"]
            history.append({
                "step": step,
                "t": t_np1,
                "aitken_iters": int(res["report"].iterations),
                "converged": bool(res["report"].converged),
                **res["metrics"],
            })
        return {
            "f_pts": pts_curr,
            "f_u": f_u,
            "f_p": f_p,
            "s_u": s_u,
            "s_v": s_v,
            "s_a": s_a,
            "s_sigma": res["s_sigma"] if history else None,
            "history": history,
        }
