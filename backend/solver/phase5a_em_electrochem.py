"""Phase 5A: Electromagnetics (FreeMHD-DtN, All-Mach IMEX-MHD), Koopman-TDFN
Battery + ROS2 Thermal Runaway, and Green H2 Electrolyzer/PEMFC bindings.
"""

from __future__ import annotations

import ctypes
from dataclasses import dataclass
from enum import IntEnum
from typing import Any, Dict, Optional, Sequence

import numpy as np

from backend.solver.native_driver import SolverReportC, get_solver_dll

PHASE5A_MHD_CONFIG_SIZE_BYTES = 96
PHASE5A_BATTERY_CONFIG_SIZE_BYTES = 88
PHASE5A_ELECTROLYZER_CONFIG_SIZE_BYTES = 96

_I64_P = ctypes.POINTER(ctypes.c_int64)
_I32_P = ctypes.POINTER(ctypes.c_int32)
_DBL_P = ctypes.POINTER(ctypes.c_double)


class Phase5aMhdMode(IntEnum):
    """Phase 5A electromagnetic / MHD solver mode."""

    FREE_MHD_DTN = 0
    IMEX_MHD = 1
    LOW_RM_APHI_HODGE = 2


class Phase5aEosType(IntEnum):
    """Real-gas equation of state selector for IMEX-MHD."""

    IDEAL_GAS = 0
    STIFFENED_GAS = 1
    NOBLE_ABEL = 2
    VAN_DER_WAALS = 3


class Phase5aBatteryMode(IntEnum):
    """Phase 5A electrochemical-thermal battery mode."""

    KOOPMAN_TDFN = 0
    SDIRK2_400CV_TDFN = 1
    ROS2_RUNAWAY = 2
    COUPLED_TDFN_RUNAWAY = 3


class Phase5aElectrolyzerMode(IntEnum):
    """PEM water electrolyzer vs PEM fuel cell mode."""

    PEM_ELECTROLYZER = 0
    PEM_FUEL_CELL = 1


class SolverPhase5aMhdConfigC(ctypes.Structure):
    """C-ABI struct matching `abi/cfd_abi.toml` (96 bytes)."""

    _fields_ = [
        ("mode", ctypes.c_int32),
        ("eos_type", ctypes.c_int32),
        ("dtn_l_max", ctypes.c_int32),
        ("max_linear_iters", ctypes.c_int32),
        ("n_steps", ctypes.c_int32),
        ("enable_supersonic_adv", ctypes.c_int32),
        ("dt", ctypes.c_double),
        ("mu0", ctypes.c_double),
        ("sigma_elec", ctypes.c_double),
        ("theta_imex", ctypes.c_double),
        ("gamma_eos", ctypes.c_double),
        ("p_inf", ctypes.c_double),
        ("b_cov", ctypes.c_double),
        ("a_vdw", ctypes.c_double),
        ("tol_rel", ctypes.c_double),
    ]


class SolverPhase5aBatteryConfigC(ctypes.Structure):
    """C-ABI struct matching `abi/cfd_abi.toml` (88 bytes)."""

    _fields_ = [
        ("mode", ctypes.c_int32),
        ("n_koopman_modes", ctypes.c_int32),
        ("n_radial_cv", ctypes.c_int32),
        ("n_steps", ctypes.c_int32),
        ("dt", ctypes.c_double),
        ("c_rate", ctypes.c_double),
        ("t_init_k", ctypes.c_double),
        ("t_ambient_k", ctypes.c_double),
        ("h_conv", ctypes.c_double),
        ("q_ext_w_m3", ctypes.c_double),
        ("t_runaway_onset_k", ctypes.c_double),
        ("soc_init", ctypes.c_double),
        ("rtol_ros2", ctypes.c_double),
    ]


class SolverPhase5aElectrolyzerConfigC(ctypes.Structure):
    """C-ABI struct matching `abi/cfd_abi.toml` (96 bytes)."""

    _fields_ = [
        ("cell_mode", ctypes.c_int32),
        ("enable_bubble_blockage", ctypes.c_int32),
        ("n_gdl_cv", ctypes.c_int32),
        ("max_gdl_iters", ctypes.c_int32),
        ("temperature_k", ctypes.c_double),
        ("p_anode_pa", ctypes.c_double),
        ("p_cathode_pa", ctypes.c_double),
        ("active_area_m2", ctypes.c_double),
        ("membrane_thickness_m", ctypes.c_double),
        ("theta_contact_deg", ctypes.c_double),
        ("s_channel", ctypes.c_double),
        ("gdl_thickness_m", ctypes.c_double),
        ("gdl_porosity", ctypes.c_double),
        ("gdl_permeability_m2", ctypes.c_double),
    ]


@dataclass
class Phase5aMhdConfig:
    """High-level configuration for FreeMHD-DtN, Low-Rm A-phi, and IMEX-MHD."""

    mode: Phase5aMhdMode = Phase5aMhdMode.FREE_MHD_DTN
    eos_type: Phase5aEosType = Phase5aEosType.IDEAL_GAS
    dtn_l_max: int = 6
    max_linear_iters: int = 2000
    n_steps: int = 1
    enable_supersonic_adv: bool = True
    dt: float = 1e-3
    mu0: float = 1.0
    sigma_elec: float = 1.0e5
    theta_imex: float = 0.5
    gamma_eos: float = 5.0 / 3.0
    p_inf: float = 0.0
    b_cov: float = 0.0
    a_vdw: float = 0.0
    tol_rel: float = 1e-13

    def to_c(self) -> SolverPhase5aMhdConfigC:
        return SolverPhase5aMhdConfigC(
            mode=int(self.mode),
            eos_type=int(self.eos_type),
            dtn_l_max=int(self.dtn_l_max),
            max_linear_iters=int(self.max_linear_iters),
            n_steps=int(self.n_steps),
            enable_supersonic_adv=1 if self.enable_supersonic_adv else 0,
            dt=float(self.dt),
            mu0=float(self.mu0),
            sigma_elec=float(self.sigma_elec),
            theta_imex=float(self.theta_imex),
            gamma_eos=float(self.gamma_eos),
            p_inf=float(self.p_inf),
            b_cov=float(self.b_cov),
            a_vdw=float(self.a_vdw),
            tol_rel=float(self.tol_rel),
        )


@dataclass
class Phase5aBatteryConfig:
    """High-level configuration for Koopman-TDFN, SDIRK2 400-CV, and ROS2 Runaway."""

    mode: Phase5aBatteryMode = Phase5aBatteryMode.KOOPMAN_TDFN
    n_koopman_modes: int = 10
    n_radial_cv: int = 400
    n_steps: int = 60
    dt: float = 2.0
    c_rate: float = 1.0
    t_init_k: float = 298.15
    t_ambient_k: float = 298.15
    h_conv: float = 2.5
    q_ext_w_m3: float = 0.0
    t_runaway_onset_k: float = 363.15
    soc_init: float = 0.95
    rtol_ros2: float = 1e-6

    def to_c(self) -> SolverPhase5aBatteryConfigC:
        return SolverPhase5aBatteryConfigC(
            mode=int(self.mode),
            n_koopman_modes=int(self.n_koopman_modes),
            n_radial_cv=int(self.n_radial_cv),
            n_steps=int(self.n_steps),
            dt=float(self.dt),
            c_rate=float(self.c_rate),
            t_init_k=float(self.t_init_k),
            t_ambient_k=float(self.t_ambient_k),
            h_conv=float(self.h_conv),
            q_ext_w_m3=float(self.q_ext_w_m3),
            t_runaway_onset_k=float(self.t_runaway_onset_k),
            soc_init=float(self.soc_init),
            rtol_ros2=float(self.rtol_ros2),
        )


@dataclass
class Phase5aElectrolyzerConfig:
    """High-level configuration for PEMWE / PEMFC MEA + Leverett-J GDL."""

    cell_mode: Phase5aElectrolyzerMode = Phase5aElectrolyzerMode.PEM_ELECTROLYZER
    enable_bubble_blockage: bool = True
    n_gdl_cv: int = 32
    max_gdl_iters: int = 200
    temperature_k: float = 353.15
    p_anode_pa: float = 101325.0
    p_cathode_pa: float = 101325.0
    active_area_m2: float = 1e-2
    membrane_thickness_m: float = 1.27e-4
    theta_contact_deg: float = 65.0
    s_channel: float = 0.88
    gdl_thickness_m: float = 2.5e-4
    gdl_porosity: float = 0.45
    gdl_permeability_m2: float = 2.0e-12

    def to_c(self) -> SolverPhase5aElectrolyzerConfigC:
        return SolverPhase5aElectrolyzerConfigC(
            cell_mode=int(self.cell_mode),
            enable_bubble_blockage=1 if self.enable_bubble_blockage else 0,
            n_gdl_cv=int(self.n_gdl_cv),
            max_gdl_iters=int(self.max_gdl_iters),
            temperature_k=float(self.temperature_k),
            p_anode_pa=float(self.p_anode_pa),
            p_cathode_pa=float(self.p_cathode_pa),
            active_area_m2=float(self.active_area_m2),
            membrane_thickness_m=float(self.membrane_thickness_m),
            theta_contact_deg=float(self.theta_contact_deg),
            s_channel=float(self.s_channel),
            gdl_thickness_m=float(self.gdl_thickness_m),
            gdl_porosity=float(self.gdl_porosity),
            gdl_permeability_m2=float(self.gdl_permeability_m2),
        )


def _opt_dbl(arr: Optional[np.ndarray]) -> Any:
    return arr.ctypes.data_as(_DBL_P) if arr is not None else ctypes.cast(0, _DBL_P)


def _opt_i32(arr: Optional[np.ndarray]) -> Any:
    return arr.ctypes.data_as(_I32_P) if arr is not None else ctypes.cast(0, _I32_P)


def _bind_phase5a(dll: ctypes.CDLL) -> None:
    if getattr(dll, "_phase5a_em_electrochem_bound", False):
        return
    mhd_p = ctypes.POINTER(SolverPhase5aMhdConfigC)
    batt_p = ctypes.POINTER(SolverPhase5aBatteryConfigC)
    elec_p = ctypes.POINTER(SolverPhase5aElectrolyzerConfigC)
    rep_p = ctypes.POINTER(SolverReportC)

    dll.cfd_solver_phase5a_mhd_free_dtn.argtypes = [
        ctypes.c_int64, ctypes.c_int64, _I64_P, _I64_P,
        _DBL_P, _DBL_P, _DBL_P, _DBL_P, _I32_P,
        _DBL_P, _DBL_P, _DBL_P, mhd_p,
        _DBL_P, _DBL_P, _DBL_P, _DBL_P, _DBL_P, _DBL_P, _DBL_P,
        _DBL_P, rep_p,
    ]
    dll.cfd_solver_phase5a_mhd_free_dtn.restype = ctypes.c_int32

    dll.cfd_solver_phase5a_mhd_imex_step.argtypes = [
        ctypes.c_int64, ctypes.c_int64, _I64_P, _I64_P,
        _DBL_P, _DBL_P, _DBL_P, _DBL_P, _I32_P, mhd_p,
        _DBL_P, _DBL_P, _DBL_P, _DBL_P, _DBL_P, _DBL_P, rep_p,
    ]
    dll.cfd_solver_phase5a_mhd_imex_step.restype = ctypes.c_int32

    dll.cfd_solver_phase5a_battery_step.argtypes = [
        batt_p, _DBL_P, _DBL_P, _DBL_P, _DBL_P, _DBL_P, _DBL_P, rep_p,
    ]
    dll.cfd_solver_phase5a_battery_step.restype = ctypes.c_int32

    dll.cfd_solver_phase5a_electrolyzer_eval.argtypes = [
        ctypes.c_int32, _DBL_P, elec_p,
        _DBL_P, _DBL_P, _DBL_P, _DBL_P, _DBL_P, _DBL_P,
        _DBL_P, _DBL_P, _DBL_P, _DBL_P, _DBL_P, _DBL_P, rep_p,
    ]
    dll.cfd_solver_phase5a_electrolyzer_eval.restype = ctypes.c_int32

    dll.cfd_solver_phase5a_verify_cuda_parity.argtypes = [
        ctypes.c_int32, _DBL_P, _DBL_P, _DBL_P, _I32_P,
    ]
    dll.cfd_solver_phase5a_verify_cuda_parity.restype = ctypes.c_int32
    dll._phase5a_em_electrochem_bound = True


class Phase5aEmElectrochemSolver:
    """High-level Python driver for Phase 5A native C++20/CUDA solvers."""

    def __init__(self) -> None:
        self._dll = get_solver_dll(strict_native=True)
        _bind_phase5a(self._dll)

    def solve_mhd_free_dtn(
        self,
        owner: np.ndarray,
        neighbour: np.ndarray,
        cell_centres: np.ndarray,
        cell_volumes: np.ndarray,
        face_centres: np.ndarray,
        face_areas: np.ndarray,
        cfg: Phase5aMhdConfig,
        *,
        face_bc_tag: Optional[np.ndarray] = None,
        j_ext_cell: Optional[np.ndarray] = None,
        u_cell: Optional[np.ndarray] = None,
        b_ext_cell: Optional[np.ndarray] = None,
    ) -> Dict[str, Any]:
        """Runs FreeMHD Spherical Harmonic DtN or Low-Rm A-phi + Hodge solver."""
        own = np.ascontiguousarray(owner, dtype=np.int64)
        nbr = np.ascontiguousarray(neighbour, dtype=np.int64)
        cc = np.ascontiguousarray(cell_centres, dtype=np.float64)
        cv = np.ascontiguousarray(cell_volumes, dtype=np.float64)
        fc = np.ascontiguousarray(face_centres, dtype=np.float64)
        fa = np.ascontiguousarray(face_areas, dtype=np.float64)
        nc, nf = int(cv.shape[0]), int(own.shape[0])

        bc = np.ascontiguousarray(face_bc_tag, dtype=np.int32) if face_bc_tag is not None else None
        je = np.ascontiguousarray(j_ext_cell, dtype=np.float64) if j_ext_cell is not None else None
        uc = np.ascontiguousarray(u_cell, dtype=np.float64) if u_cell is not None else None
        be = np.ascontiguousarray(b_ext_cell, dtype=np.float64) if b_ext_cell is not None else None

        a_out = np.zeros((nc, 3), dtype=np.float64)
        b_out = np.zeros((nc, 3), dtype=np.float64)
        phib_out = np.zeros(nf, dtype=np.float64)
        phie_out = np.zeros(nc, dtype=np.float64)
        j_out = np.zeros((nc, 3), dtype=np.float64)
        lor_out = np.zeros((nc, 3), dtype=np.float64)
        qj_out = np.zeros(nc, dtype=np.float64)
        tel = np.zeros(6, dtype=np.float64)
        c_cfg = cfg.to_c()
        rep = SolverReportC()

        rc = self._dll.cfd_solver_phase5a_mhd_free_dtn(
            nc, nf, own.ctypes.data_as(_I64_P), nbr.ctypes.data_as(_I64_P),
            cc.ctypes.data_as(_DBL_P), cv.ctypes.data_as(_DBL_P),
            fc.ctypes.data_as(_DBL_P), fa.ctypes.data_as(_DBL_P),
            _opt_i32(bc), _opt_dbl(je), _opt_dbl(uc), _opt_dbl(be),
            ctypes.byref(c_cfg),
            a_out.ctypes.data_as(_DBL_P), b_out.ctypes.data_as(_DBL_P),
            phib_out.ctypes.data_as(_DBL_P), phie_out.ctypes.data_as(_DBL_P),
            j_out.ctypes.data_as(_DBL_P), lor_out.ctypes.data_as(_DBL_P),
            qj_out.ctypes.data_as(_DBL_P), tel.ctypes.data_as(_DBL_P), ctypes.byref(rep),
        )
        if rc != 0:
            raise RuntimeError(f"cfd_solver_phase5a_mhd_free_dtn failed with rc={rc}")
        return {
            "A_vec": a_out, "B": b_out, "phi_B_face": phib_out, "phi_e": phie_out,
            "J": j_out, "lorentz": lor_out, "q_joule": qj_out,
            "max_div_b": float(tel[0]), "total_joule_w": float(tel[1]),
            "max_b_mag": float(tel[2]), "max_lorentz_mag": float(tel[3]),
            "dtn_r_eff": float(tel[4]), "linear_iters": int(tel[5]),
            "elapsed_ms": float(rep.elapsed_ms),
        }

    def step_mhd_imex(
        self,
        owner: np.ndarray,
        neighbour: np.ndarray,
        cell_centres: np.ndarray,
        cell_volumes: np.ndarray,
        face_centres: np.ndarray,
        face_areas: np.ndarray,
        rho: np.ndarray,
        u: np.ndarray,
        p: np.ndarray,
        b: np.ndarray,
        cfg: Phase5aMhdConfig,
        *,
        face_bc_tag: Optional[np.ndarray] = None,
    ) -> Dict[str, Any]:
        """Advances All-Mach / All-Alfven IMEX-MHD with real-gas EOS & Hodge cleaning."""
        own = np.ascontiguousarray(owner, dtype=np.int64)
        nbr = np.ascontiguousarray(neighbour, dtype=np.int64)
        cc = np.ascontiguousarray(cell_centres, dtype=np.float64)
        cv = np.ascontiguousarray(cell_volumes, dtype=np.float64)
        fc = np.ascontiguousarray(face_centres, dtype=np.float64)
        fa = np.ascontiguousarray(face_areas, dtype=np.float64)
        bc = np.ascontiguousarray(face_bc_tag, dtype=np.int32) if face_bc_tag is not None else None
        nc, nf = int(cv.shape[0]), int(own.shape[0])

        rho_io = np.array(rho, dtype=np.float64, copy=True, order="C")
        u_io = np.array(u, dtype=np.float64, copy=True, order="C")
        p_io = np.array(p, dtype=np.float64, copy=True, order="C")
        b_io = np.array(b, dtype=np.float64, copy=True, order="C")
        phib_io = np.zeros(nf, dtype=np.float64)
        tel = np.zeros(6, dtype=np.float64)
        c_cfg = cfg.to_c()
        rep = SolverReportC()

        rc = self._dll.cfd_solver_phase5a_mhd_imex_step(
            nc, nf, own.ctypes.data_as(_I64_P), nbr.ctypes.data_as(_I64_P),
            cc.ctypes.data_as(_DBL_P), cv.ctypes.data_as(_DBL_P),
            fc.ctypes.data_as(_DBL_P), fa.ctypes.data_as(_DBL_P),
            _opt_i32(bc), ctypes.byref(c_cfg),
            rho_io.ctypes.data_as(_DBL_P), u_io.ctypes.data_as(_DBL_P),
            p_io.ctypes.data_as(_DBL_P), b_io.ctypes.data_as(_DBL_P),
            phib_io.ctypes.data_as(_DBL_P), tel.ctypes.data_as(_DBL_P), ctypes.byref(rep),
        )
        if rc != 0:
            raise RuntimeError(f"cfd_solver_phase5a_mhd_imex_step failed with rc={rc}")
        return {
            "rho": rho_io, "U": u_io, "p": p_io, "B": b_io, "phi_B_face": phib_io,
            "max_div_b": float(tel[0]), "min_pressure": float(tel[1]),
            "min_density": float(tel[2]), "total_mag_energy": float(tel[3]),
            "total_kin_energy": float(tel[4]), "max_cfl_acoustic": float(tel[5]),
            "elapsed_ms": float(rep.elapsed_ms),
        }

    def run_battery_tdfn(
        self,
        cfg: Phase5aBatteryConfig,
        *,
        initial_runaway_state: Optional[Sequence[float]] = None,
    ) -> Dict[str, Any]:
        """Runs Koopman-TDFN, 400-CV SDIRK2, ROS2 Runaway, or Coupled Handoff."""
        n = int(cfg.n_steps)
        state = (
            np.array(initial_runaway_state, dtype=np.float64, copy=True)
            if initial_runaway_state is not None
            else np.array([0.15, 0.75, 0.04, 1.0, 0.033, cfg.t_init_k], dtype=np.float64)
        )
        v_out = np.zeros(n, dtype=np.float64)
        t_out = np.zeros(n, dtype=np.float64)
        soc_out = np.zeros(n, dtype=np.float64)
        q_out = np.zeros(n, dtype=np.float64)
        tel = np.zeros(8, dtype=np.float64)
        c_cfg = cfg.to_c()
        rep = SolverReportC()

        rc = self._dll.cfd_solver_phase5a_battery_step(
            ctypes.byref(c_cfg), state.ctypes.data_as(_DBL_P),
            v_out.ctypes.data_as(_DBL_P), t_out.ctypes.data_as(_DBL_P),
            soc_out.ctypes.data_as(_DBL_P), q_out.ctypes.data_as(_DBL_P),
            tel.ctypes.data_as(_DBL_P), ctypes.byref(rep),
        )
        if rc != 0:
            raise RuntimeError(f"cfd_solver_phase5a_battery_step failed with rc={rc}")
        return {
            "v_term": v_out, "t_cell": t_out, "soc": soc_out, "q_total": q_out,
            "final_runaway_state": state,
            "final_v_term_v": float(tel[0]), "final_t_k": float(tel[1]),
            "final_soc": float(tel[2]), "max_t_k": float(tel[3]),
            "solid_diff_ms": float(tel[4]), "runaway_energy_rel_err": float(tel[5]),
            "runaway_triggered": bool(tel[6] > 0.5), "ros2_steps_taken": int(tel[7]),
            "elapsed_ms": float(rep.elapsed_ms),
        }

    def eval_electrolyzer_polarization(
        self,
        j_app: Sequence[float] | np.ndarray,
        cfg: Phase5aElectrolyzerConfig,
    ) -> Dict[str, Any]:
        """Evaluates PEMWE/PEMFC polarization curve + Leverett-J GDL saturation."""
        j_arr = np.ascontiguousarray(j_app, dtype=np.float64)
        n = int(j_arr.shape[0])
        v_out = np.zeros(n, dtype=np.float64)
        erev_out = np.zeros(n, dtype=np.float64)
        act_out = np.zeros(n, dtype=np.float64)
        ohm_out = np.zeros(n, dtype=np.float64)
        conc_out = np.zeros(n, dtype=np.float64)
        th_out = np.zeros(n, dtype=np.float64)
        sl_out = np.zeros(n, dtype=np.float64)
        h2_out = np.zeros(n, dtype=np.float64)
        o2_out = np.zeros(n, dtype=np.float64)
        q_out = np.zeros(n, dtype=np.float64)
        eff_out = np.zeros(n, dtype=np.float64)
        tel = np.zeros(6, dtype=np.float64)
        c_cfg = cfg.to_c()
        rep = SolverReportC()

        rc = self._dll.cfd_solver_phase5a_electrolyzer_eval(
            n, j_arr.ctypes.data_as(_DBL_P), ctypes.byref(c_cfg),
            v_out.ctypes.data_as(_DBL_P), erev_out.ctypes.data_as(_DBL_P),
            act_out.ctypes.data_as(_DBL_P), ohm_out.ctypes.data_as(_DBL_P),
            conc_out.ctypes.data_as(_DBL_P), th_out.ctypes.data_as(_DBL_P),
            sl_out.ctypes.data_as(_DBL_P), h2_out.ctypes.data_as(_DBL_P),
            o2_out.ctypes.data_as(_DBL_P), q_out.ctypes.data_as(_DBL_P),
            eff_out.ctypes.data_as(_DBL_P), tel.ctypes.data_as(_DBL_P), ctypes.byref(rep),
        )
        if rc != 0:
            raise RuntimeError(f"cfd_solver_phase5a_electrolyzer_eval failed with rc={rc}")
        return {
            "j_app": j_arr, "v_cell": v_out, "e_rev": erev_out,
            "eta_act": act_out, "eta_ohm": ohm_out, "eta_conc": conc_out,
            "theta_gas": th_out, "s_l_cl": sl_out,
            "n_dot_h2": h2_out, "n_dot_o2": o2_out,
            "q_heat_w": q_out, "efficiency": eff_out,
            "max_faraday_stoich_err": float(tel[0]), "max_theta_gas": float(tel[1]),
            "min_s_l_cl": float(tel[2]), "max_s_l_cl": float(tel[3]),
            "mean_efficiency": float(tel[4]), "max_gdl_residual": float(tel[5]),
            "elapsed_ms": float(rep.elapsed_ms),
        }

    def verify_cuda_parity(self, n_cells: int = 1024) -> Dict[str, Any]:
        """Verifies all 4 zero-atomic Gather-Only Phase 5A kernels (CPU vs GPU)."""
        max_err = np.zeros(4, dtype=np.float64)
        cpu_ms = np.zeros(4, dtype=np.float64)
        gpu_ms = np.zeros(4, dtype=np.float64)
        gpu_used = ctypes.c_int32(0)
        rc = self._dll.cfd_solver_phase5a_verify_cuda_parity(
            int(n_cells),
            max_err.ctypes.data_as(_DBL_P),
            cpu_ms.ctypes.data_as(_DBL_P),
            gpu_ms.ctypes.data_as(_DBL_P),
            ctypes.byref(gpu_used),
        )
        if rc != 0:
            raise RuntimeError(f"cfd_solver_phase5a_verify_cuda_parity failed with rc={rc}")
        names = ("lorentz_joule_hodge", "imex_mhd_spmv", "koopman_bv_runaway", "electrolyzer_bubble")
        return {
            "gpu_used": bool(gpu_used.value != 0),
            "kernels": {
                names[i]: {
                    "max_err": float(max_err[i]),
                    "cpu_ms": float(cpu_ms[i]),
                    "gpu_ms": float(gpu_ms[i]),
                }
                for i in range(4)
            },
        }
