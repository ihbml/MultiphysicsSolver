"""Phase 3D: Native Species & Stiff Chemistry Solver (ROS3P, Linear MPRK22, EDC/PaSR, Transport & Catalysis)."""

from __future__ import annotations

import ctypes
from dataclasses import dataclass
from enum import IntEnum
from typing import Any, Dict, Optional

import numpy as np

from backend.solver.native_driver import SolverReportC, get_solver_dll


class ChemistryMechanism(IntEnum):
    H2_O2_AR_9S = 0
    CH4_AIR_5S = 1
    SYNGAS_CH4_CO_H2_AIR_7S = 2


class ChemistryIntegrator(IntEnum):
    ROS3P = 0
    MPRK22 = 1


class ChemistryReactorMode(IntEnum):
    CONST_P = 0
    CONST_V = 1


class ChemistryTciMode(IntEnum):
    LAMINAR = 0
    EDC = 1
    PASR = 2


class SolverChemistryConfigC(ctypes.Structure):
    _fields_ = [
        ("mechanism_id", ctypes.c_int32),
        ("integrator_mode", ctypes.c_int32),
        ("reactor_mode", ctypes.c_int32),
        ("tci_mode", ctypes.c_int32),
        ("enable_soret", ctypes.c_int32),
        ("enable_wall_catalysis", ctypes.c_int32),
        ("max_substeps", ctypes.c_int32),
        ("pad0", ctypes.c_int32),
        ("dt", ctypes.c_double),
        ("rtol", ctypes.c_double),
        ("atol", ctypes.c_double),
        ("pressure_pa", ctypes.c_double),
        ("mprk_alpha", ctypes.c_double),
        ("wall_washcoat_thickness", ctypes.c_double),
        ("wall_tortuosity", ctypes.c_double),
    ]


@dataclass
class ChemistryConfig:
    mechanism_id: ChemistryMechanism = ChemistryMechanism.H2_O2_AR_9S
    integrator_mode: ChemistryIntegrator = ChemistryIntegrator.ROS3P
    reactor_mode: ChemistryReactorMode = ChemistryReactorMode.CONST_P
    tci_mode: ChemistryTciMode = ChemistryTciMode.LAMINAR
    enable_soret: bool = True
    enable_wall_catalysis: bool = False
    max_substeps: int = 5000
    dt: float = 1e-4
    rtol: float = 1e-8
    atol: float = 1e-14
    pressure_pa: float = 101325.0
    mprk_alpha: float = 1.0
    wall_washcoat_thickness: float = 5e-5
    wall_tortuosity: float = 3.0

    def to_c(self) -> SolverChemistryConfigC:
        return SolverChemistryConfigC(
            mechanism_id=int(self.mechanism_id),
            integrator_mode=int(self.integrator_mode),
            reactor_mode=int(self.reactor_mode),
            tci_mode=int(self.tci_mode),
            enable_soret=1 if self.enable_soret else 0,
            enable_wall_catalysis=1 if self.enable_wall_catalysis else 0,
            max_substeps=int(self.max_substeps),
            pad0=0,
            dt=float(self.dt),
            rtol=float(self.rtol),
            atol=float(self.atol),
            pressure_pa=float(self.pressure_pa),
            mprk_alpha=float(self.mprk_alpha),
            wall_washcoat_thickness=float(self.wall_washcoat_thickness),
            wall_tortuosity=float(self.wall_tortuosity),
        )


def _bind_chemistry(dll: ctypes.CDLL) -> None:
    if getattr(dll, "_phase3d_bound", False):
        return
    dbl_p = ctypes.POINTER(ctypes.c_double)
    dll.cfd_solver_step_stiff_chemistry.argtypes = [
        ctypes.c_int64, ctypes.c_int32, ctypes.POINTER(SolverChemistryConfigC),
        dbl_p, dbl_p, dbl_p, dbl_p, dbl_p, dbl_p, dbl_p, ctypes.POINTER(SolverReportC),
    ]
    dll.cfd_solver_step_stiff_chemistry.restype = ctypes.c_int32

    dll.cfd_solver_eval_species_transport_catalysis.argtypes = [
        ctypes.c_int64, ctypes.c_int32, ctypes.POINTER(SolverChemistryConfigC),
        dbl_p, dbl_p, dbl_p, dbl_p, dbl_p, dbl_p,
        dbl_p, dbl_p, dbl_p, dbl_p, dbl_p,
    ]
    dll.cfd_solver_eval_species_transport_catalysis.restype = ctypes.c_int32
    dll._phase3d_bound = True


class ChemistrySolver:
    """High-level wrapper for Phase 3D Stiff Chemistry, TCI, Transport & Wall Catalysis."""

    def __init__(self) -> None:
        self._dll = get_solver_dll(strict_native=True)
        _bind_chemistry(self._dll)

    def step_chemistry(
        self,
        y_init: np.ndarray,
        t_init: np.ndarray,
        rho_init: np.ndarray,
        config: ChemistryConfig,
        *,
        k_turb: Optional[np.ndarray] = None,
        eps_turb: Optional[np.ndarray] = None,
        nu_lam: Optional[np.ndarray] = None,
        check_jacobian: bool = False,
    ) -> Dict[str, Any]:
        y_arr = np.ascontiguousarray(y_init, dtype=np.float64).copy()
        if y_arr.ndim == 1:
            y_arr = y_arr.reshape(1, -1)
        nc, ns = int(y_arr.shape[0]), int(y_arr.shape[1])
        t_arr = np.ascontiguousarray(t_init, dtype=np.float64).reshape(nc).copy()
        rho_arr = np.ascontiguousarray(rho_init, dtype=np.float64).reshape(nc).copy()

        dbl_p = ctypes.POINTER(ctypes.c_double)
        def _dp(arr: Optional[np.ndarray]) -> Any:
            return arr.ctypes.data_as(dbl_p) if arr is not None else ctypes.cast(0, dbl_p)

        kt_a = np.ascontiguousarray(k_turb, dtype=np.float64) if k_turb is not None else None
        et_a = np.ascontiguousarray(eps_turb, dtype=np.float64) if eps_turb is not None else None
        nu_a = np.ascontiguousarray(nu_lam, dtype=np.float64) if nu_lam is not None else None
        jac_err = ctypes.c_double(0.0)
        rep = SolverReportC()
        c_cfg = config.to_c()

        rc = self._dll.cfd_solver_step_stiff_chemistry(
            nc, ns, ctypes.byref(c_cfg),
            _dp(kt_a), _dp(et_a), _dp(nu_a),
            _dp(y_arr), _dp(t_arr), _dp(rho_arr),
            ctypes.byref(jac_err) if check_jacobian else ctypes.cast(0, dbl_p),
            ctypes.byref(rep),
        )
        if rc != 0:
            raise RuntimeError(f"cfd_solver_step_stiff_chemistry failed with rc={rc}")
        return {
            "y": y_arr,
            "t": t_arr,
            "rho": rho_arr,
            "jacobian_fd_err": float(jac_err.value) if check_jacobian else None,
            "report": rep,
        }

    def eval_transport_and_catalysis(
        self,
        y_cell: np.ndarray,
        t_cell: np.ndarray,
        p_cell: np.ndarray,
        config: ChemistryConfig,
        *,
        grad_y: Optional[np.ndarray] = None,
        grad_t: Optional[np.ndarray] = None,
        wall_dn: Optional[np.ndarray] = None,
    ) -> Dict[str, Any]:
        y_arr = np.ascontiguousarray(y_cell, dtype=np.float64)
        if y_arr.ndim == 1:
            y_arr = y_arr.reshape(1, -1)
        nc, ns = int(y_arr.shape[0]), int(y_arr.shape[1])
        t_arr = np.ascontiguousarray(t_cell, dtype=np.float64).reshape(nc)
        p_arr = np.ascontiguousarray(p_cell, dtype=np.float64).reshape(nc)

        dbl_p = ctypes.POINTER(ctypes.c_double)
        def _dp(arr: Optional[np.ndarray]) -> Any:
            return arr.ctypes.data_as(dbl_p) if arr is not None else ctypes.cast(0, dbl_p)

        gy_a = np.ascontiguousarray(grad_y, dtype=np.float64) if grad_y is not None else None
        gt_a = np.ascontiguousarray(grad_t, dtype=np.float64) if grad_t is not None else None
        dn_a = np.ascontiguousarray(wall_dn, dtype=np.float64) if wall_dn is not None else None

        mu_out = np.zeros(nc, dtype=np.float64)
        dkm_out = np.zeros((nc, ns), dtype=np.float64)
        j_out = np.zeros((nc, ns, 3), dtype=np.float64) if gy_a is not None else None
        yw_out = np.zeros((nc, ns), dtype=np.float64) if (config.enable_wall_catalysis and dn_a is not None) else None
        eta_out = np.zeros((nc, ns), dtype=np.float64) if (config.enable_wall_catalysis and dn_a is not None) else None
        c_cfg = config.to_c()

        rc = self._dll.cfd_solver_eval_species_transport_catalysis(
            nc, ns, ctypes.byref(c_cfg),
            _dp(y_arr), _dp(gy_a), _dp(gt_a), _dp(t_arr), _dp(p_arr), _dp(dn_a),
            _dp(mu_out), _dp(dkm_out), _dp(j_out), _dp(yw_out), _dp(eta_out),
        )
        if rc != 0:
            raise RuntimeError(f"cfd_solver_eval_species_transport_catalysis failed with rc={rc}")
        return {
            "mu_mix": mu_out,
            "d_km": dkm_out,
            "j_diff": j_out,
            "y_wall": yw_out,
            "eta_thiele": eta_out,
        }
