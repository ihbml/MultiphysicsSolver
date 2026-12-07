"""Phase 3C: Native Acoustics Solver (Helmholtz-PML BSR2 + CSL, Gor'kov, Farassat 1A FWH, Proudman)."""

from __future__ import annotations

import ctypes
from dataclasses import dataclass
from enum import IntEnum
from typing import Any, Dict, Optional, Sequence, Tuple

import numpy as np

from backend.meshing.models import UnstructuredMesh
from backend.solver.native_driver import SolverReportC, get_solver_dll


class AcousticsModel(IntEnum):
    HELMHOLTZ_PML = 0
    FWH_1A = 1
    PROUDMAN_RANS = 2


class AcousticsPrecond(IntEnum):
    JACOBI = 0
    CSL_ILU0 = 1
    CSL_ISAI0 = 2


class SolverAcousticsConfigC(ctypes.Structure):
    _fields_ = [
        ("model", ctypes.c_int32),
        ("precond_mode", ctypes.c_int32),
        ("max_iters", ctypes.c_int32),
        ("restart_m", ctypes.c_int32),
        ("omega_rad_s", ctypes.c_double),
        ("rho0", ctypes.c_double),
        ("c0", ctypes.c_double),
        ("csl_beta", ctypes.c_double),
        ("pml_thickness", ctypes.c_double),
        ("pml_sigma_max", ctypes.c_double),
        ("tol_rel", ctypes.c_double),
        ("particle_radius", ctypes.c_double),
        ("rho_particle", ctypes.c_double),
        ("c_particle", ctypes.c_double),
        ("p_ref", ctypes.c_double),
        ("pad0", ctypes.c_double),
    ]


@dataclass
class AcousticsConfig:
    model: AcousticsModel = AcousticsModel.HELMHOLTZ_PML
    precond_mode: AcousticsPrecond = AcousticsPrecond.CSL_ILU0
    max_iters: int = 400
    restart_m: int = 30
    omega_rad_s: float = 2.0 * np.pi * 1000.0
    rho0: float = 1.225
    c0: float = 343.0
    csl_beta: float = 0.5
    pml_thickness: float = 0.0
    pml_sigma_max: float = 0.0
    tol_rel: float = 1e-9
    particle_radius: float = 1e-5
    rho_particle: float = 1050.0
    c_particle: float = 2350.0
    p_ref: float = 20e-6

    def to_c(self) -> SolverAcousticsConfigC:
        return SolverAcousticsConfigC(
            model=int(self.model),
            precond_mode=int(self.precond_mode),
            max_iters=int(self.max_iters),
            restart_m=int(self.restart_m),
            omega_rad_s=float(self.omega_rad_s),
            rho0=float(self.rho0),
            c0=float(self.c0),
            csl_beta=float(self.csl_beta),
            pml_thickness=float(self.pml_thickness),
            pml_sigma_max=float(self.pml_sigma_max),
            tol_rel=float(self.tol_rel),
            particle_radius=float(self.particle_radius),
            rho_particle=float(self.rho_particle),
            c_particle=float(self.c_particle),
            p_ref=float(self.p_ref),
            pad0=0.0,
        )


def _bind_acoustics(dll: ctypes.CDLL) -> None:
    if getattr(dll, "_phase3c_bound", False):
        return
    dbl_p = ctypes.POINTER(ctypes.c_double)
    i64_p = ctypes.POINTER(ctypes.c_int64)
    i32_p = ctypes.POINTER(ctypes.c_int32)

    dll.cfd_solver_run_acoustics_helmholtz.argtypes = [
        ctypes.c_int64, ctypes.c_int64, i64_p, i64_p,
        dbl_p, dbl_p, dbl_p, dbl_p,
        dbl_p, dbl_p, dbl_p, dbl_p,
        i32_p, dbl_p, dbl_p, dbl_p,
        dbl_p, dbl_p,
        ctypes.POINTER(SolverAcousticsConfigC),
        dbl_p, dbl_p, dbl_p, dbl_p, dbl_p,
        ctypes.POINTER(SolverReportC),
    ]
    dll.cfd_solver_run_acoustics_helmholtz.restype = ctypes.c_int32

    dll.cfd_solver_eval_fwh_farassat1a.argtypes = [
        ctypes.c_int32, ctypes.c_int32, ctypes.c_int32,
        dbl_p, dbl_p, dbl_p, dbl_p, dbl_p, dbl_p, dbl_p, dbl_p,
        ctypes.c_int32, dbl_p, ctypes.c_int32, dbl_p,
        ctypes.POINTER(SolverAcousticsConfigC),
        dbl_p, dbl_p, dbl_p, ctypes.c_int32, dbl_p, dbl_p,
    ]
    dll.cfd_solver_eval_fwh_farassat1a.restype = ctypes.c_int32
    dll._phase3c_bound = True


class AcousticsSolver:
    """High-level wrapper for Phase 3C Helmholtz-PML, Gor'kov, Proudman, and Farassat 1A FWH."""

    def __init__(self) -> None:
        self._dll = get_solver_dll(strict_native=True)
        _bind_acoustics(self._dll)

    def solve_helmholtz(
        self,
        mesh: UnstructuredMesh,
        config: AcousticsConfig,
        *,
        rho_cell: Optional[np.ndarray] = None,
        c_cell: Optional[np.ndarray] = None,
        src_complex: Optional[np.ndarray] = None,
        face_bc_type: Optional[np.ndarray] = None,
        face_bc_val: Optional[np.ndarray] = None,
        pml_box_inner: Optional[Sequence[float]] = None,
        k_turb: Optional[np.ndarray] = None,
        eps_turb: Optional[np.ndarray] = None,
        compute_gorkov: bool = False,
    ) -> Dict[str, Any]:
        nc = int(mesh.num_cells)
        nf = int(mesh.num_faces)
        owner = np.ascontiguousarray(mesh.owner, dtype=np.int64)
        neighbour = np.ascontiguousarray(mesh.neighbour, dtype=np.int64)
        cc = np.ascontiguousarray(mesh.cell_centres, dtype=np.float64)
        cv = np.ascontiguousarray(mesh.cell_volumes, dtype=np.float64)
        fc = np.ascontiguousarray(mesh.face_centres, dtype=np.float64)
        fa = np.ascontiguousarray(mesh.face_areas, dtype=np.float64)

        dbl_p = ctypes.POINTER(ctypes.c_double)
        i32_p = ctypes.POINTER(ctypes.c_int32)
        def _dp(arr: Optional[np.ndarray]) -> Any:
            return arr.ctypes.data_as(dbl_p) if arr is not None else ctypes.cast(0, dbl_p)

        rho_a = np.ascontiguousarray(rho_cell, dtype=np.float64) if rho_cell is not None else None
        c_a = np.ascontiguousarray(c_cell, dtype=np.float64) if c_cell is not None else None
        src_re = np.ascontiguousarray(np.real(src_complex), dtype=np.float64) if src_complex is not None else None
        src_im = np.ascontiguousarray(np.imag(src_complex), dtype=np.float64) if src_complex is not None else None
        bct_a = np.ascontiguousarray(face_bc_type, dtype=np.int32) if face_bc_type is not None else None
        bcr_a = np.ascontiguousarray(np.real(face_bc_val), dtype=np.float64) if face_bc_val is not None else None
        bci_a = np.ascontiguousarray(np.imag(face_bc_val), dtype=np.float64) if face_bc_val is not None else None
        pml_a = np.ascontiguousarray(pml_box_inner, dtype=np.float64) if pml_box_inner is not None else None
        kt_a = np.ascontiguousarray(k_turb, dtype=np.float64) if k_turb is not None else None
        et_a = np.ascontiguousarray(eps_turb, dtype=np.float64) if eps_turb is not None else None

        p_re = np.zeros(nc, dtype=np.float64)
        p_im = np.zeros(nc, dtype=np.float64)
        gork_u = np.zeros(nc, dtype=np.float64) if compute_gorkov else None
        f_rad = np.zeros((nc, 3), dtype=np.float64) if compute_gorkov else None
        pa_out = np.zeros(nc, dtype=np.float64) if (kt_a is not None and et_a is not None) else None
        rep = SolverReportC()
        c_cfg = config.to_c()

        rc = self._dll.cfd_solver_run_acoustics_helmholtz(
            nc, nf,
            owner.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
            neighbour.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
            _dp(cc), _dp(cv), _dp(fc), _dp(fa),
            _dp(rho_a), _dp(c_a), _dp(src_re), _dp(src_im),
            bct_a.ctypes.data_as(i32_p) if bct_a is not None else ctypes.cast(0, i32_p),
            _dp(bcr_a), _dp(bci_a), _dp(pml_a),
            _dp(kt_a), _dp(et_a),
            ctypes.byref(c_cfg),
            _dp(p_re), _dp(p_im), _dp(gork_u), _dp(f_rad), _dp(pa_out),
            ctypes.byref(rep),
        )
        if rc != 0:
            raise RuntimeError(f"cfd_solver_run_acoustics_helmholtz failed with rc={rc}")
        return {
            "p_complex": p_re + 1j * p_im,
            "gorkov_u": gork_u,
            "f_rad": f_rad,
            "proudman_pa": pa_out,
            "report": rep,
        }

    def eval_fwh(
        self,
        times: np.ndarray,
        patch_pos: np.ndarray,
        patch_normal: np.ndarray,
        patch_area: np.ndarray,
        patch_p: np.ndarray,
        observer_pos: np.ndarray,
        obs_times: np.ndarray,
        config: AcousticsConfig,
        *,
        patch_vel_surf: Optional[np.ndarray] = None,
        patch_vel_fluid: Optional[np.ndarray] = None,
        patch_rho: Optional[np.ndarray] = None,
        permeable: bool = False,
        third_oct_fc: Optional[np.ndarray] = None,
    ) -> Dict[str, Any]:
        t_arr = np.ascontiguousarray(times, dtype=np.float64)
        pos_a = np.ascontiguousarray(patch_pos, dtype=np.float64)
        nrm_a = np.ascontiguousarray(patch_normal, dtype=np.float64)
        area_a = np.ascontiguousarray(patch_area, dtype=np.float64)
        p_a = np.ascontiguousarray(patch_p, dtype=np.float64)
        obs_a = np.ascontiguousarray(observer_pos, dtype=np.float64).reshape(-1, 3)
        ot_a = np.ascontiguousarray(obs_times, dtype=np.float64)

        n_times = int(t_arr.shape[0])
        n_patches = int(area_a.shape[1])
        n_obs = int(obs_a.shape[0])
        n_ot = int(ot_a.shape[0])

        dbl_p = ctypes.POINTER(ctypes.c_double)
        def _dp(arr: Optional[np.ndarray]) -> Any:
            return arr.ctypes.data_as(dbl_p) if arr is not None else ctypes.cast(0, dbl_p)

        vs_a = np.ascontiguousarray(patch_vel_surf, dtype=np.float64) if patch_vel_surf is not None else None
        vf_a = np.ascontiguousarray(patch_vel_fluid, dtype=np.float64) if patch_vel_fluid is not None else None
        rho_a = np.ascontiguousarray(patch_rho, dtype=np.float64) if patch_rho is not None else None
        fc_a = np.ascontiguousarray(third_oct_fc, dtype=np.float64) if third_oct_fc is not None else None
        n_bands = int(fc_a.shape[0]) if fc_a is not None else 0

        pt_out = np.zeros((n_obs, n_ot), dtype=np.float64)
        pl_out = np.zeros((n_obs, n_ot), dtype=np.float64)
        oaspl = np.zeros(n_obs, dtype=np.float64)
        spl_3 = np.zeros((n_obs, n_bands), dtype=np.float64) if n_bands > 0 else None
        c_cfg = config.to_c()

        rc = self._dll.cfd_solver_eval_fwh_farassat1a(
            n_patches, n_times, n_obs,
            _dp(t_arr), _dp(pos_a), _dp(nrm_a), _dp(area_a),
            _dp(vs_a), _dp(vf_a), _dp(rho_a), _dp(p_a),
            1 if permeable else 0,
            _dp(obs_a), n_ot, _dp(ot_a),
            ctypes.byref(c_cfg),
            _dp(pt_out), _dp(pl_out), _dp(oaspl),
            n_bands, _dp(fc_a), _dp(spl_3),
        )
        if rc != 0:
            raise RuntimeError(f"cfd_solver_eval_fwh_farassat1a failed with rc={rc}")
        return {
            "p_thickness": pt_out,
            "p_loading": pl_out,
            "p_total": pt_out + pl_out,
            "oaspl_db": oaspl,
            "third_oct_spl_db": spl_3,
        }
