"""Phase 5D Python bindings for Icing (faMesh), All-Knudsen AP-DUGKS & Ablation,
LTNE/3D-Biot Poroelasticity, Monolithic Vibroacoustics & 4 Gather-Only CUDA Kernels.

All C-ABI structs match `abi/cfd_abi.toml` byte-for-byte and are verified at
build and load time via `tools/abi_gen.py`.
"""

from __future__ import annotations

import ctypes
from dataclasses import dataclass
from enum import IntEnum
from typing import Any, Dict, Optional, Sequence

import numpy as np

from backend.solver.native_driver import SolverReportC, get_solver_dll


class Phase5dIcingRegime(IntEnum):
    """4-regime Messinger/Myers surface icing states."""

    DRY = 0
    RIME = 1
    GLAZE = 2
    RUNNING_WET = 3


class Phase5dDugksMode(IntEnum):
    """Kinetic AP-DUGKS & charring ablation modes."""

    AP_DUGKS_POISEUILLE = 0
    VDUGKS_HYBRID_SWITCH = 1
    CHARRING_ABLATION = 2


class Phase5dBiotVibroMode(IntEnum):
    """Porous LTNE, Biot poroelasticity, and vibroacoustic FSI modes."""

    LTNE_HEX = 0
    BIOT_POROELASTIC = 1
    VIBROACOUSTIC_FSI = 2


class SolverPhase5dIcingConfigC(ctypes.Structure):
    """C-ABI struct matching `SolverPhase5dIcingConfigC` (128 bytes)."""

    _fields_ = [
        ("n_sweeps", ctypes.c_int32),
        ("enable_runback", ctypes.c_int32),
        ("n_substeps", ctypes.c_int32),
        ("pad0", ctypes.c_int32),
        ("dt_accretion", ctypes.c_double),
        ("t_inf_k", ctypes.c_double),
        ("t_sub_k", ctypes.c_double),
        ("p_inf_pa", ctypes.c_double),
        ("v_inf_m_s", ctypes.c_double),
        ("lwc_kg_m3", ctypes.c_double),
        ("rh_inf", ctypes.c_double),
        ("h_sub", ctypes.c_double),
        ("r_rec", ctypes.c_double),
        ("rho_ice", ctypes.c_double),
        ("k_ice", ctypes.c_double),
        ("l_f", ctypes.c_double),
        ("mvd_um", ctypes.c_double),
        ("chord_m", ctypes.c_double),
    ]


class SolverPhase5dDugksAblationConfigC(ctypes.Structure):
    """C-ABI struct matching `SolverPhase5dDugksAblationConfigC` (144 bytes)."""

    _fields_ = [
        ("mode", ctypes.c_int32),
        ("nx_gh", ctypes.c_int32),
        ("ny_half", ctypes.c_int32),
        ("n_steps", ctypes.c_int32),
        ("dt", ctypes.c_double),
        ("knudsen", ctypes.c_double),
        ("t_wall_k", ctypes.c_double),
        ("a_x_drive", ctypes.c_double),
        ("prandtl", ctypes.c_double),
        ("kn_switch_hi", ctypes.c_double),
        ("kn_switch_lo", ctypes.c_double),
        ("rho_virgin", ctypes.c_double),
        ("rho_char", ctypes.c_double),
        ("c_h0", ctypes.c_double),
        ("lambda_blow", ctypes.c_double),
        ("h_recovery", ctypes.c_double),
        ("slab_length_m", ctypes.c_double),
        ("emissivity", ctypes.c_double),
        ("k_virgin", ctypes.c_double),
        ("k_char", ctypes.c_double),
    ]


class SolverPhase5dBiotVibroConfigC(ctypes.Structure):
    """C-ABI struct matching `SolverPhase5dBiotVibroConfigC` (144 bytes)."""

    _fields_ = [
        ("mode", ctypes.c_int32),
        ("n_cells_solid", ctypes.c_int32),
        ("n_cells_fluid", ctypes.c_int32),
        ("n_steps", ctypes.c_int32),
        ("dt", ctypes.c_double),
        ("young_modulus", ctypes.c_double),
        ("poisson_ratio", ctypes.c_double),
        ("alpha_biot", ctypes.c_double),
        ("m_biot", ctypes.c_double),
        ("k_perm", ctypes.c_double),
        ("mu_fluid", ctypes.c_double),
        ("biot_stab_tau", ctypes.c_double),
        ("rho_solid", ctypes.c_double),
        ("eta_loss", ctypes.c_double),
        ("rho_fluid", ctypes.c_double),
        ("c_fluid", ctypes.c_double),
        ("omega_rad_s", ctypes.c_double),
        ("pml_length_m", ctypes.c_double),
        ("pml_sigma_max", ctypes.c_double),
        ("pml_3d_weight", ctypes.c_double),
    ]


@dataclass
class Phase5dIcingConfig:
    """High-level configuration for 4-regime Messinger/Myers icing."""

    n_sweeps: int = 8
    enable_runback: bool = True
    n_substeps: int = 4
    dt_accretion: float = 60.0
    t_inf_k: float = 268.15
    t_sub_k: float = 268.15
    p_inf_pa: float = 101325.0
    v_inf_m_s: float = 80.0
    lwc_kg_m3: float = 5.0e-4
    rh_inf: float = 0.90
    h_sub: float = 50.0
    r_rec: float = 0.89
    rho_ice: float = 917.0
    k_ice: float = 2.2
    l_f: float = 333500.0
    mvd_um: float = 20.0
    chord_m: float = 0.5334

    def to_c(self) -> SolverPhase5dIcingConfigC:
        return SolverPhase5dIcingConfigC(
            n_sweeps=int(self.n_sweeps),
            enable_runback=1 if self.enable_runback else 0,
            n_substeps=int(self.n_substeps),
            pad0=0,
            dt_accretion=float(self.dt_accretion),
            t_inf_k=float(self.t_inf_k),
            t_sub_k=float(self.t_sub_k),
            p_inf_pa=float(self.p_inf_pa),
            v_inf_m_s=float(self.v_inf_m_s),
            lwc_kg_m3=float(self.lwc_kg_m3),
            rh_inf=float(self.rh_inf),
            h_sub=float(self.h_sub),
            r_rec=float(self.r_rec),
            rho_ice=float(self.rho_ice),
            k_ice=float(self.k_ice),
            l_f=float(self.l_f),
            mvd_um=float(self.mvd_um),
            chord_m=float(self.chord_m),
        )


@dataclass
class Phase5dDugksAblationConfig:
    """High-level configuration for All-Knudsen AP-DUGKS & charring ablation."""

    mode: Phase5dDugksMode = Phase5dDugksMode.AP_DUGKS_POISEUILLE
    nx_gh: int = 8
    ny_half: int = 16
    n_steps: int = 3000
    dt: float = 0.0
    knudsen: float = 1.0
    t_wall_k: float = 300.0
    a_x_drive: float = 1.0
    prandtl: float = 2.0 / 3.0
    kn_switch_hi: float = 0.05
    kn_switch_lo: float = 0.02
    rho_virgin: float = 1450.0
    rho_char: float = 1100.0
    c_h0: float = 0.35
    lambda_blow: float = 0.50
    h_recovery: float = 2.5e7
    slab_length_m: float = 0.04
    emissivity: float = 0.85
    k_virgin: float = 0.40
    k_char: float = 1.20

    def to_c(self) -> SolverPhase5dDugksAblationConfigC:
        return SolverPhase5dDugksAblationConfigC(
            mode=int(self.mode),
            nx_gh=int(self.nx_gh),
            ny_half=int(self.ny_half),
            n_steps=int(self.n_steps),
            dt=float(self.dt),
            knudsen=float(self.knudsen),
            t_wall_k=float(self.t_wall_k),
            a_x_drive=float(self.a_x_drive),
            prandtl=float(self.prandtl),
            kn_switch_hi=float(self.kn_switch_hi),
            kn_switch_lo=float(self.kn_switch_lo),
            rho_virgin=float(self.rho_virgin),
            rho_char=float(self.rho_char),
            c_h0=float(self.c_h0),
            lambda_blow=float(self.lambda_blow),
            h_recovery=float(self.h_recovery),
            slab_length_m=float(self.slab_length_m),
            emissivity=float(self.emissivity),
            k_virgin=float(self.k_virgin),
            k_char=float(self.k_char),
        )


@dataclass
class Phase5dBiotVibroConfig:
    """High-level configuration for LTNE/HEX, Biot poroelasticity, & Vibroacoustics."""

    mode: Phase5dBiotVibroMode = Phase5dBiotVibroMode.BIOT_POROELASTIC
    n_cells_solid: int = 24
    n_cells_fluid: int = 96
    n_steps: int = 80
    dt: float = 0.0
    young_modulus: float = 1.0e8
    poisson_ratio: float = 0.25
    alpha_biot: float = 0.90
    m_biot: float = 1.0e9
    k_perm: float = 1.0e-11
    mu_fluid: float = 1.0e-3
    biot_stab_tau: float = 0.0
    rho_solid: float = 2700.0
    eta_loss: float = 0.01
    rho_fluid: float = 1000.0
    c_fluid: float = 1500.0
    omega_rad_s: float = 2.0 * np.pi * 1200.0
    pml_length_m: float = 0.30
    pml_sigma_max: float = 4.0e4
    pml_3d_weight: float = 0.25

    def to_c(self) -> SolverPhase5dBiotVibroConfigC:
        return SolverPhase5dBiotVibroConfigC(
            mode=int(self.mode),
            n_cells_solid=int(self.n_cells_solid),
            n_cells_fluid=int(self.n_cells_fluid),
            n_steps=int(self.n_steps),
            dt=float(self.dt),
            young_modulus=float(self.young_modulus),
            poisson_ratio=float(self.poisson_ratio),
            alpha_biot=float(self.alpha_biot),
            m_biot=float(self.m_biot),
            k_perm=float(self.k_perm),
            mu_fluid=float(self.mu_fluid),
            biot_stab_tau=float(self.biot_stab_tau),
            rho_solid=float(self.rho_solid),
            eta_loss=float(self.eta_loss),
            rho_fluid=float(self.rho_fluid),
            c_fluid=float(self.c_fluid),
            omega_rad_s=float(self.omega_rad_s),
            pml_length_m=float(self.pml_length_m),
            pml_sigma_max=float(self.pml_sigma_max),
            pml_3d_weight=float(self.pml_3d_weight),
        )


def _dptr(arr: Optional[np.ndarray]) -> ctypes.POINTER(ctypes.c_double):
    if arr is None:
        return ctypes.POINTER(ctypes.c_double)()
    return arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double))


def _iptr(arr: Optional[np.ndarray]) -> ctypes.POINTER(ctypes.c_int32):
    if arr is None:
        return ctypes.POINTER(ctypes.c_int32)()
    return arr.ctypes.data_as(ctypes.POINTER(ctypes.c_int32))


def run_phase5d_icing(
    area: Sequence[float],
    h_c: Sequence[float],
    beta: Sequence[float],
    cfg: Optional[Phase5dIcingConfig] = None,
    q_anti: Optional[Sequence[float]] = None,
    up_row_ptr: Optional[Sequence[int]] = None,
    up_col_idx: Optional[Sequence[int]] = None,
    up_frac: Optional[Sequence[float]] = None,
    b_ice_init: Optional[Sequence[float]] = None,
) -> Dict[str, Any]:
    """Runs 4-regime Messinger/Myers icing + gather-only upstream runback CSR."""
    dll = get_solver_dll(strict_native=True)
    cfg = cfg or Phase5dIcingConfig()
    area_a = np.ascontiguousarray(area, dtype=np.float64)
    hc_a = np.ascontiguousarray(h_c, dtype=np.float64)
    beta_a = np.ascontiguousarray(beta, dtype=np.float64)
    n = int(area_a.size)
    q_a = np.ascontiguousarray(q_anti, dtype=np.float64) if q_anti is not None else None
    ur_a = np.ascontiguousarray(up_row_ptr, dtype=np.int32) if up_row_ptr is not None else None
    uc_a = np.ascontiguousarray(up_col_idx, dtype=np.int32) if up_col_idx is not None else None
    uf_a = np.ascontiguousarray(up_frac, dtype=np.float64) if up_frac is not None else None
    b_io = (
        np.ascontiguousarray(b_ice_init, dtype=np.float64).copy()
        if b_ice_init is not None
        else np.zeros(n, dtype=np.float64)
    )
    t_out = np.zeros(n, dtype=np.float64)
    f_out = np.zeros(n, dtype=np.float64)
    mi_out = np.zeros(n, dtype=np.float64)
    me_out = np.zeros(n, dtype=np.float64)
    mr_out = np.zeros(n, dtype=np.float64)
    reg_out = np.zeros(n, dtype=np.int32)
    tel = np.zeros(8, dtype=np.float64)
    rep = SolverReportC()
    c_cfg = cfg.to_c()

    fn = dll.cfd_solver_phase5d_icing_eval
    fn.restype = ctypes.c_int32
    fn.argtypes = [
        ctypes.c_int32,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(SolverPhase5dIcingConfigC),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(SolverReportC),
    ]
    rc = fn(
        n, _dptr(area_a), _dptr(hc_a), _dptr(beta_a), _dptr(q_a),
        _iptr(ur_a), _iptr(uc_a), _dptr(uf_a), ctypes.byref(c_cfg),
        _dptr(b_io), _dptr(t_out), _dptr(f_out), _dptr(mi_out),
        _dptr(me_out), _dptr(mr_out), _iptr(reg_out), _dptr(tel),
        ctypes.byref(rep),
    )
    if rc != 0:
        raise RuntimeError(f"cfd_solver_phase5d_icing_eval failed with rc={rc}")
    return {
        "b_ice": b_io,
        "t_surf": t_out,
        "f_freeze": f_out,
        "m_ice": mi_out,
        "m_evap": me_out,
        "m_rb": mr_out,
        "regime": reg_out,
        "max_mass_rel_err": float(tel[0]),
        "max_enthalpy_rel_err": float(tel[1]),
        "total_ice_mass_kg": float(tel[2]),
        "total_runback_out_kg_s": float(tel[3]),
        "max_b_ice_m": float(tel[4]),
        "langmuir_k_inertia": float(tel[5]),
        "langmuir_beta_stag": float(tel[6]),
        "n_glaze_faces": int(round(tel[7])),
        "elapsed_ms": float(rep.elapsed_ms),
    }


def run_phase5d_vdugks(
    ny_cells: int = 32,
    cfg: Optional[Phase5dDugksAblationConfig] = None,
) -> Dict[str, Any]:
    """Runs All-Knudsen AP-DUGKS Poiseuille & Hybrid Kn_GLL V-DUGKS switcher."""
    dll = get_solver_dll(strict_native=True)
    cfg = cfg or Phase5dDugksAblationConfig()
    ux = np.zeros(ny_cells, dtype=np.float64)
    qx = np.zeros(ny_cells, dtype=np.float64)
    kn_gll = np.zeros(ny_cells, dtype=np.float64)
    act = np.zeros(ny_cells, dtype=np.int32)
    tel = np.zeros(8, dtype=np.float64)
    rep = SolverReportC()
    c_cfg = cfg.to_c()

    fn = dll.cfd_solver_phase5d_vdugks_eval
    fn.restype = ctypes.c_int32
    fn.argtypes = [
        ctypes.c_int32,
        ctypes.POINTER(SolverPhase5dDugksAblationConfigC),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(SolverReportC),
    ]
    rc = fn(
        int(ny_cells), ctypes.byref(c_cfg), _dptr(ux), _dptr(qx),
        _dptr(kn_gll), _iptr(act), _dptr(tel), ctypes.byref(rep),
    )
    if rc != 0:
        raise RuntimeError(f"cfd_solver_phase5d_vdugks_eval failed with rc={rc}")
    return {
        "ux": ux,
        "qx": qx,
        "kn_gll": kn_gll,
        "active_dvs": act,
        "mass_flow_Q": float(tel[0]),
        "kn_input": float(tel[1]),
        "max_gram_mass_err": float(tel[2]),
        "max_gram_energy_err": float(tel[3]),
        "hybrid_active_frac": float(tel[4]),
        "hybrid_ram_savings_pct": float(tel[5]),
        "hybrid_flux_continuity_err": float(tel[6]),
        "n_dvs_total": int(round(tel[7])),
        "elapsed_ms": float(rep.elapsed_ms),
    }


def run_phase5d_ablation(
    n_cells: int = 64,
    cfg: Optional[Phase5dDugksAblationConfig] = None,
) -> Dict[str, Any]:
    """Runs 1D charring-pyrolysis ablation + Mickley blowing + nonlinear SEB."""
    dll = get_solver_dll(strict_native=True)
    cfg = cfg or Phase5dDugksAblationConfig(mode=Phase5dDugksMode.CHARRING_ABLATION)
    t_out = np.zeros(n_cells, dtype=np.float64)
    rho_out = np.zeros(n_cells, dtype=np.float64)
    mdot_g = np.zeros(n_cells, dtype=np.float64)
    tel = np.zeros(8, dtype=np.float64)
    rep = SolverReportC()
    c_cfg = cfg.to_c()

    fn = dll.cfd_solver_phase5d_ablation_eval
    fn.restype = ctypes.c_int32
    fn.argtypes = [
        ctypes.c_int32,
        ctypes.POINTER(SolverPhase5dDugksAblationConfigC),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(SolverReportC),
    ]
    rc = fn(
        int(n_cells), ctypes.byref(c_cfg), _dptr(t_out), _dptr(rho_out),
        _dptr(mdot_g), _dptr(tel), ctypes.byref(rep),
    )
    if rc != 0:
        raise RuntimeError(f"cfd_solver_phase5d_ablation_eval failed with rc={rc}")
    return {
        "temperature_k": t_out,
        "rho_solid": rho_out,
        "mdot_gas": mdot_g,
        "s_dot_m_s": float(tel[0]),
        "s_dot_analytical_m_s": float(tel[1]),
        "t_surface_k": float(tel[2]),
        "mass_conservation_err": float(tel[3]),
        "seb_residual_rel": float(tel[4]),
        "blowing_ratio_phi": float(tel[5]),
        "total_recession_m": float(tel[6]),
        "char_fraction_mean": float(tel[7]),
        "elapsed_ms": float(rep.elapsed_ms),
    }


def run_phase5d_biot_vibro(
    n_cells: int = 32,
    cfg: Optional[Phase5dBiotVibroConfig] = None,
) -> Dict[str, Any]:
    """Runs LTNE/HEX, Terzaghi-Biot poroelasticity, or Vibroacoustic FSI."""
    dll = get_solver_dll(strict_native=True)
    cfg = cfg or Phase5dBiotVibroConfig()
    if cfg.mode == Phase5dBiotVibroMode.VIBROACOUSTIC_FSI:
        fa = np.zeros(cfg.n_cells_solid, dtype=np.float64)
        fb = np.zeros(cfg.n_cells_fluid, dtype=np.float64)
        fc = np.zeros(cfg.n_cells_fluid, dtype=np.float64)
    else:
        fa = np.zeros(n_cells, dtype=np.float64)
        fb = np.zeros(n_cells, dtype=np.float64)
        fc = np.zeros(n_cells, dtype=np.float64)
    tel = np.zeros(8, dtype=np.float64)
    rep = SolverReportC()
    c_cfg = cfg.to_c()

    fn = dll.cfd_solver_phase5d_biot_vibro_eval
    fn.restype = ctypes.c_int32
    fn.argtypes = [
        ctypes.c_int32,
        ctypes.POINTER(SolverPhase5dBiotVibroConfigC),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(SolverReportC),
    ]
    rc = fn(
        int(n_cells), ctypes.byref(c_cfg), _dptr(fa), _dptr(fb), _dptr(fc),
        _dptr(tel), ctypes.byref(rep),
    )
    if rc != 0:
        raise RuntimeError(f"cfd_solver_phase5d_biot_vibro_eval failed with rc={rc}")

    if cfg.mode == Phase5dBiotVibroMode.LTNE_HEX:
        return {
            "t_fluid": fa,
            "t_solid": fb,
            "q_vol": fc,
            "energy_balance_rel_err": float(tel[0]),
            "hex_effectiveness": float(tel[1]),
            "max_tf_k": float(tel[2]),
            "max_ts_k": float(tel[3]),
            "darcy_dp_pa": float(tel[4]),
            "elapsed_ms": float(rep.elapsed_ms),
        }
    if cfg.mode == Phase5dBiotVibroMode.BIOT_POROELASTIC:
        return {
            "u_z": fa,
            "p": fb,
            "p_exact": fc,
            "consolidation_l2_rel_err": float(tel[0]),
            "undrained_p0_ratio": float(tel[1]),
            "max_checkerboard_osc": float(tel[2]),
            "max_disp_m": float(tel[3]),
            "dirac_power_rel_err": float(tel[4]),
            "final_time_s": float(tel[5]),
            "elapsed_ms": float(rep.elapsed_ms),
        }
    return {
        "u_abs": fa,
        "p_abs": fb,
        "p_real": fc,
        "active_power_rel_err": float(tel[0]),
        "dry_res_freq_hz": float(tel[1]),
        "wet_res_freq_hz": float(tel[2]),
        "added_mass_shift_pct": float(tel[3]),
        "pml_reflection_ratio": float(tel[4]),
        "dirac_power_in_w": float(tel[5]),
        "dirac_power_out_w": float(tel[6]),
        "fsi_interface_residual": float(tel[7]),
        "elapsed_ms": float(rep.elapsed_ms),
    }


def verify_phase5d_cuda_parity(n_items: int = 256) -> Dict[str, Any]:
    """Verifies all 4 gather-only FP64 Phase 5D CUDA kernels against CPU."""
    dll = get_solver_dll(strict_native=True)
    max_err = np.zeros(4, dtype=np.float64)
    cpu_ms = np.zeros(4, dtype=np.float64)
    gpu_ms = np.zeros(4, dtype=np.float64)
    gpu_used = ctypes.c_int32(0)

    fn = dll.cfd_solver_phase5d_verify_cuda_parity
    fn.restype = ctypes.c_int32
    fn.argtypes = [
        ctypes.c_int32,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int32),
    ]
    rc = fn(
        int(n_items), _dptr(max_err), _dptr(cpu_ms), _dptr(gpu_ms),
        ctypes.byref(gpu_used),
    )
    if rc != 0:
        raise RuntimeError(f"cfd_solver_phase5d_verify_cuda_parity failed with rc={rc}")
    names = ["messinger_icing", "vdugks_face_flux", "biot_ltne_residual", "vibroacoustic_spmv"]
    return {
        "gpu_used": bool(gpu_used.value),
        "kernels": {
            name: {
                "max_err": float(max_err[i]),
                "cpu_ms": float(cpu_ms[i]),
                "gpu_ms": float(gpu_ms[i]),
            }
            for i, name in enumerate(names)
        },
        "max_err_overall": float(np.max(max_err)),
    }
