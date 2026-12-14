"""Phase 5C: LPBF Melting/Solidification + Multi-Bounce Fresnel Raytracing,
High-Wi Bernoulli-Frechet Log-Conformation Viscoelasticity, 4-Way GPU CFD-DEM
and Adaptive Wheeler QMOM/EQMOM Python bindings.
"""

from __future__ import annotations

import ctypes
from dataclasses import dataclass
from enum import IntEnum
from typing import Any, Dict, Optional, Sequence

import numpy as np

from backend.solver.native_driver import SolverReportC, get_solver_dll

PHASE5C_LPBF_CONFIG_SIZE_BYTES = 160
PHASE5C_VISCO_CONFIG_SIZE_BYTES = 112
PHASE5C_DEM_QMOM_CONFIG_SIZE_BYTES = 120

_I32_P = ctypes.POINTER(ctypes.c_int32)
_DBL_P = ctypes.POINTER(ctypes.c_double)


class Phase5cInterfaceScheme(IntEnum):
    PLIC = 0
    THINC = 1


class Phase5cElasticModel(IntEnum):
    OLDROYD_B = 0
    GIESEKUS = 1
    LINEAR_PTT = 2
    EXPONENTIAL_PTT = 3


class Phase5cViscosityModel(IntEnum):
    NEWTONIAN = 0
    CARREAU_YASUDA = 1
    HERSCHEL_BULKLEY = 2


class Phase5cDragModel(IntEnum):
    CREEPING = 0
    GIDASPOW = 1
    PLATELET_2026 = 2


class SolverPhase5cLpbfConfigC(ctypes.Structure):
    """C-ABI struct matching `abi/cfd_abi.toml` (160 bytes)."""

    _fields_ = [
        ("interface_scheme", ctypes.c_int32),
        ("max_ray_bounces", ctypes.c_int32),
        ("n_rays", ctypes.c_int32),
        ("n_steps", ctypes.c_int32),
        ("dt", ctypes.c_double),
        ("rho_metal", ctypes.c_double),
        ("cp_metal", ctypes.c_double),
        ("k_metal", ctypes.c_double),
        ("mu_metal", ctypes.c_double),
        ("latent_heat", ctypes.c_double),
        ("t_solidus", ctypes.c_double),
        ("t_liquidus", ctypes.c_double),
        ("mush_coeff", ctypes.c_double),
        ("sigma0", ctypes.c_double),
        ("dsigma_dt", ctypes.c_double),
        ("t_boil", ctypes.c_double),
        ("recoil_factor", ctypes.c_double),
        ("opt_n", ctypes.c_double),
        ("opt_k", ctypes.c_double),
        ("laser_power_w", ctypes.c_double),
        ("laser_radius_m", ctypes.c_double),
        ("wall_t_k", ctypes.c_double),
    ]


class SolverPhase5cViscoConfigC(ctypes.Structure):
    """C-ABI struct matching `abi/cfd_abi.toml` (112 bytes)."""

    _fields_ = [
        ("elastic_model", ctypes.c_int32),
        ("viscosity_model", ctypes.c_int32),
        ("high_order_entropy", ctypes.c_int32),
        ("n_steps", ctypes.c_int32),
        ("dt", ctypes.c_double),
        ("rho", ctypes.c_double),
        ("lambda_relax", ctypes.c_double),
        ("eta_polymer", ctypes.c_double),
        ("mobility_alpha", ctypes.c_double),
        ("extensibility_eps", ctypes.c_double),
        ("mu_solvent", ctypes.c_double),
        ("mu_inf", ctypes.c_double),
        ("yield_stress", ctypes.c_double),
        ("power_index", ctypes.c_double),
        ("devss_gamma", ctypes.c_double),
        ("grad_p", ctypes.c_double),
    ]


class SolverPhase5cDemQmomConfigC(ctypes.Structure):
    """C-ABI struct matching `abi/cfd_abi.toml` (120 bytes)."""

    _fields_ = [
        ("drag_model", ctypes.c_int32),
        ("n_steps", ctypes.c_int32),
        ("qmom_nodes", ctypes.c_int32),
        ("enable_eqmom", ctypes.c_int32),
        ("dt", ctypes.c_double),
        ("young_eff", ctypes.c_double),
        ("shear_eff", ctypes.c_double),
        ("restitution", ctypes.c_double),
        ("friction", ctypes.c_double),
        ("rolling_angle", ctypes.c_double),
        ("rho_gas", ctypes.c_double),
        ("mu_gas", ctypes.c_double),
        ("gravity_z", ctypes.c_double),
        ("coalescence_rate", ctypes.c_double),
        ("breakup_rate", ctypes.c_double),
        ("daughter_vol_frac", ctypes.c_double),
        ("log_variance", ctypes.c_double),
    ]


@dataclass
class Phase5cLpbfConfig:
    """High-level configuration for LPBF melting/solidification & Fresnel raytracing."""

    interface_scheme: Phase5cInterfaceScheme = Phase5cInterfaceScheme.PLIC
    max_ray_bounces: int = 32
    n_rays: int = 64
    n_steps: int = 500
    dt: float = 1e-6
    rho_metal: float = 7600.0
    cp_metal: float = 720.0
    k_metal: float = 28.0
    mu_metal: float = 0.006
    latent_heat: float = 2.7e5
    t_solidus: float = 1650.0
    t_liquidus: float = 1700.0
    mush_coeff: float = 1.0e8
    sigma0: float = 1.8
    dsigma_dt: float = -4.0e-4
    t_boil: float = 3100.0
    recoil_factor: float = 0.54
    opt_n: float = 2.8
    opt_k: float = 4.1
    laser_power_w: float = 250.0
    laser_radius_m: float = 40e-6
    wall_t_k: float = 2200.0

    def to_c(self) -> SolverPhase5cLpbfConfigC:
        return SolverPhase5cLpbfConfigC(
            interface_scheme=int(self.interface_scheme),
            max_ray_bounces=int(self.max_ray_bounces),
            n_rays=int(self.n_rays),
            n_steps=int(self.n_steps),
            dt=float(self.dt),
            rho_metal=float(self.rho_metal),
            cp_metal=float(self.cp_metal),
            k_metal=float(self.k_metal),
            mu_metal=float(self.mu_metal),
            latent_heat=float(self.latent_heat),
            t_solidus=float(self.t_solidus),
            t_liquidus=float(self.t_liquidus),
            mush_coeff=float(self.mush_coeff),
            sigma0=float(self.sigma0),
            dsigma_dt=float(self.dsigma_dt),
            t_boil=float(self.t_boil),
            recoil_factor=float(self.recoil_factor),
            opt_n=float(self.opt_n),
            opt_k=float(self.opt_k),
            laser_power_w=float(self.laser_power_w),
            laser_radius_m=float(self.laser_radius_m),
            wall_t_k=float(self.wall_t_k),
        )


@dataclass
class Phase5cViscoConfig:
    """High-level configuration for High-Wi Log-Conformation viscoelasticity."""

    elastic_model: Phase5cElasticModel = Phase5cElasticModel.GIESEKUS
    viscosity_model: Phase5cViscosityModel = Phase5cViscosityModel.NEWTONIAN
    high_order_entropy: bool = True
    n_steps: int = 10
    dt: float = 1e-3
    rho: float = 1.0
    lambda_relax: float = 2.5
    eta_polymer: float = 0.5
    mobility_alpha: float = 0.2
    extensibility_eps: float = 0.05
    mu_solvent: float = 0.5
    mu_inf: float = 0.01
    yield_stress: float = 0.0
    power_index: float = 0.6
    devss_gamma: float = 0.1
    grad_p: float = 0.0

    def to_c(self) -> SolverPhase5cViscoConfigC:
        return SolverPhase5cViscoConfigC(
            elastic_model=int(self.elastic_model),
            viscosity_model=int(self.viscosity_model),
            high_order_entropy=1 if self.high_order_entropy else 0,
            n_steps=int(self.n_steps),
            dt=float(self.dt),
            rho=float(self.rho),
            lambda_relax=float(self.lambda_relax),
            eta_polymer=float(self.eta_polymer),
            mobility_alpha=float(self.mobility_alpha),
            extensibility_eps=float(self.extensibility_eps),
            mu_solvent=float(self.mu_solvent),
            mu_inf=float(self.mu_inf),
            yield_stress=float(self.yield_stress),
            power_index=float(self.power_index),
            devss_gamma=float(self.devss_gamma),
            grad_p=float(self.grad_p),
        )


@dataclass
class Phase5cDemQmomConfig:
    """High-level configuration for 4-Way CFD-DEM and QMOM/EQMOM PBE."""

    drag_model: Phase5cDragModel = Phase5cDragModel.GIDASPOW
    n_steps: int = 10
    qmom_nodes: int = 3
    enable_eqmom: bool = False
    dt: float = 1e-4
    young_eff: float = 2.0e5
    shear_eff: float = 8.0e4
    restitution: float = 0.8
    friction: float = 0.35
    rolling_angle: float = 0.03
    rho_gas: float = 1.2
    mu_gas: float = 1.8e-5
    gravity_z: float = 0.0
    coalescence_rate: float = 0.1
    breakup_rate: float = 0.05
    daughter_vol_frac: float = 0.5
    log_variance: float = 0.0

    def to_c(self) -> SolverPhase5cDemQmomConfigC:
        return SolverPhase5cDemQmomConfigC(
            drag_model=int(self.drag_model),
            n_steps=int(self.n_steps),
            qmom_nodes=int(self.qmom_nodes),
            enable_eqmom=1 if self.enable_eqmom else 0,
            dt=float(self.dt),
            young_eff=float(self.young_eff),
            shear_eff=float(self.shear_eff),
            restitution=float(self.restitution),
            friction=float(self.friction),
            rolling_angle=float(self.rolling_angle),
            rho_gas=float(self.rho_gas),
            mu_gas=float(self.mu_gas),
            gravity_z=float(self.gravity_z),
            coalescence_rate=float(self.coalescence_rate),
            breakup_rate=float(self.breakup_rate),
            daughter_vol_frac=float(self.daughter_vol_frac),
            log_variance=float(self.log_variance),
        )


def _opt_dbl(arr: Optional[np.ndarray]) -> Any:
    return arr.ctypes.data_as(_DBL_P) if arr is not None else ctypes.cast(0, _DBL_P)


def _bind_phase5c(dll: ctypes.CDLL) -> None:
    if getattr(dll, "_phase5c_mfg_visco_dem_bound", False):
        return
    lpbf_p = ctypes.POINTER(SolverPhase5cLpbfConfigC)
    visco_p = ctypes.POINTER(SolverPhase5cViscoConfigC)
    dem_p = ctypes.POINTER(SolverPhase5cDemQmomConfigC)
    rep_p = ctypes.POINTER(SolverReportC)

    dll.cfd_solver_phase5c_lpbf_eval.argtypes = [
        ctypes.c_int32, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        lpbf_p, _DBL_P, _DBL_P, _DBL_P, _DBL_P, _DBL_P, rep_p,
    ]
    dll.cfd_solver_phase5c_lpbf_eval.restype = ctypes.c_int32

    dll.cfd_solver_phase5c_visco_step.argtypes = [
        ctypes.c_int32, visco_p, _DBL_P, _DBL_P,
        _DBL_P, _DBL_P, _DBL_P, _DBL_P, _DBL_P, _DBL_P, rep_p,
    ]
    dll.cfd_solver_phase5c_visco_step.restype = ctypes.c_int32

    dll.cfd_solver_phase5c_dem_step.argtypes = [
        ctypes.c_int32, dem_p,
        _DBL_P, _DBL_P, _DBL_P, _DBL_P, _DBL_P, _DBL_P, _DBL_P,
        _DBL_P, ctypes.c_double, _DBL_P, rep_p,
    ]
    dll.cfd_solver_phase5c_dem_step.restype = ctypes.c_int32

    dll.cfd_solver_phase5c_qmom_step.argtypes = [
        ctypes.c_int32, dem_p, _DBL_P, _DBL_P, _DBL_P, _DBL_P, rep_p,
    ]
    dll.cfd_solver_phase5c_qmom_step.restype = ctypes.c_int32

    dll.cfd_solver_phase5c_verify_cuda_parity.argtypes = [
        ctypes.c_int32, _DBL_P, _DBL_P, _DBL_P, _I32_P,
    ]
    dll.cfd_solver_phase5c_verify_cuda_parity.restype = ctypes.c_int32
    dll._phase5c_mfg_visco_dem_bound = True


class Phase5cMfgViscoDemSolver:
    """High-level Python driver for Phase 5C native C++20/CUDA solvers."""

    def __init__(self) -> None:
        self._dll = get_solver_dll(strict_native=True)
        _bind_phase5c(self._dll)

    def eval_lpbf(
        self,
        e_init: np.ndarray,
        dx_stefan: float,
        cfg: Phase5cLpbfConfig,
        *,
        keyhole_depth_m: float = 3.0e-4,
        keyhole_radius_m: float = 6.0e-5,
    ) -> Dict[str, Any]:
        """Runs Kahan-compensated 1D Stefan, Birikh layer, and Fresnel raytracing."""
        e_io = np.array(e_init, dtype=np.float64, copy=True, order="C")
        n = int(e_io.shape[0])
        t_out = np.zeros(n, dtype=np.float64)
        f_out = np.zeros(n, dtype=np.float64)
        u_bir = np.zeros(n, dtype=np.float64)
        tel = np.zeros(10, dtype=np.float64)
        c_cfg = cfg.to_c()
        rep = SolverReportC()
        rc = self._dll.cfd_solver_phase5c_lpbf_eval(
            n, float(dx_stefan), float(keyhole_depth_m), float(keyhole_radius_m),
            ctypes.byref(c_cfg), e_io.ctypes.data_as(_DBL_P),
            t_out.ctypes.data_as(_DBL_P), f_out.ctypes.data_as(_DBL_P),
            u_bir.ctypes.data_as(_DBL_P), tel.ctypes.data_as(_DBL_P), ctypes.byref(rep),
        )
        if rc != 0:
            raise RuntimeError(f"cfd_solver_phase5c_lpbf_eval failed with rc={rc}")
        return {
            "E": e_io, "T": t_out, "f_liq": f_out, "u_birikh": u_bir,
            "stefan_energy_rel_err": float(tel[0]), "melt_front_m": float(tel[1]),
            "birikh_net_flux": float(tel[2]), "ray_incident_w": float(tel[3]),
            "ray_absorbed_w": float(tel[4]), "ray_escaped_w": float(tel[5]),
            "ray_unresolved_w": float(tel[6]), "ray_single_bounce_absorbed_w": float(tel[7]),
            "peak_recoil_pa": float(tel[8]), "ray_total_hits": int(tel[9]),
            "elapsed_ms": float(rep.elapsed_ms),
        }

    def step_viscoelastic(
        self,
        psi_init: np.ndarray,
        grad_u: np.ndarray,
        cfg: Phase5cViscoConfig,
    ) -> Dict[str, Any]:
        """Advances High-Wi Bernoulli-Frechet Log-Conformation tensors."""
        psi_io = np.array(psi_init, dtype=np.float64, copy=True, order="C").reshape(-1, 3, 3)
        g_in = np.ascontiguousarray(grad_u, dtype=np.float64).reshape(-1, 3, 3)
        nc = int(psi_io.shape[0])
        b_out = np.zeros((nc, 3, 3), dtype=np.float64)
        tau_out = np.zeros((nc, 3, 3), dtype=np.float64)
        e_out = np.zeros(nc, dtype=np.float64)
        d_out = np.zeros(nc, dtype=np.float64)
        me_out = np.zeros(nc, dtype=np.float64)
        tel = np.zeros(6, dtype=np.float64)
        c_cfg = cfg.to_c()
        rep = SolverReportC()
        rc = self._dll.cfd_solver_phase5c_visco_step(
            nc, ctypes.byref(c_cfg), psi_io.ctypes.data_as(_DBL_P), g_in.ctypes.data_as(_DBL_P),
            b_out.ctypes.data_as(_DBL_P), tau_out.ctypes.data_as(_DBL_P),
            e_out.ctypes.data_as(_DBL_P), d_out.ctypes.data_as(_DBL_P),
            me_out.ctypes.data_as(_DBL_P), tel.ctypes.data_as(_DBL_P), ctypes.byref(rep),
        )
        if rc != 0:
            raise RuntimeError(f"cfd_solver_phase5c_visco_step failed with rc={rc}")
        return {
            "psi": psi_io, "B": b_out, "tau": tau_out,
            "energy": e_out, "dissipation": d_out, "min_eig": me_out,
            "min_eig_b": float(tel[0]), "max_entropy_excess": float(tel[1]),
            "total_elastic_energy": float(tel[2]), "total_dissipation": float(tel[3]),
            "channel_max_n1": float(tel[4]), "channel_max_u": float(tel[5]),
            "elapsed_ms": float(rep.elapsed_ms),
        }

    def step_dem(
        self,
        pos: np.ndarray,
        vel: np.ndarray,
        omega: np.ndarray,
        axis: np.ndarray,
        radius: np.ndarray,
        mass: np.ndarray,
        aspect: np.ndarray,
        cfg: Phase5cDemQmomConfig,
        *,
        u_fluid: Optional[Sequence[float] | np.ndarray] = None,
        fluid_vol_m3: float = 0.0,
    ) -> Dict[str, Any]:
        """Advances 3D DEM with Morton hash, 32-band MDR Mindlin & optional 4-way fluid."""
        p_io = np.array(pos, dtype=np.float64, copy=True, order="C").reshape(-1, 3)
        v_io = np.array(vel, dtype=np.float64, copy=True, order="C").reshape(-1, 3)
        w_io = np.array(omega, dtype=np.float64, copy=True, order="C").reshape(-1, 3)
        a_io = np.array(axis, dtype=np.float64, copy=True, order="C").reshape(-1, 3)
        r_in = np.ascontiguousarray(radius, dtype=np.float64)
        m_in = np.ascontiguousarray(mass, dtype=np.float64)
        asp_in = np.ascontiguousarray(aspect, dtype=np.float64)
        u_fl = np.array(u_fluid, dtype=np.float64, copy=True) if u_fluid is not None else None
        np_cnt = int(p_io.shape[0])
        tel = np.zeros(6, dtype=np.float64)
        c_cfg = cfg.to_c()
        rep = SolverReportC()
        rc = self._dll.cfd_solver_phase5c_dem_step(
            np_cnt, ctypes.byref(c_cfg),
            p_io.ctypes.data_as(_DBL_P), v_io.ctypes.data_as(_DBL_P),
            w_io.ctypes.data_as(_DBL_P), a_io.ctypes.data_as(_DBL_P),
            r_in.ctypes.data_as(_DBL_P), m_in.ctypes.data_as(_DBL_P), asp_in.ctypes.data_as(_DBL_P),
            _opt_dbl(u_fl), float(fluid_vol_m3), tel.ctypes.data_as(_DBL_P), ctypes.byref(rep),
        )
        if rc != 0:
            raise RuntimeError(f"cfd_solver_phase5c_dem_step failed with rc={rc}")
        return {
            "pos": p_io, "vel": v_io, "omega": w_io, "axis": a_io, "u_fluid": u_fl,
            "total_momentum": np.array([tel[0], tel[1], tel[2]], dtype=np.float64),
            "total_kinetic_energy": float(tel[3]),
            "total_contacts": int(tel[4]), "hash_candidates": int(tel[5]),
            "elapsed_ms": float(rep.elapsed_ms),
        }

    def step_qmom(
        self,
        moments: np.ndarray,
        cfg: Phase5cDemQmomConfig,
    ) -> Dict[str, Any]:
        """Advances Adaptive Wheeler QMOM / Lognormal EQMOM realizable PBE."""
        m_io = np.array(moments, dtype=np.float64, copy=True, order="C").reshape(-1, 6)
        nc = int(m_io.shape[0])
        qx = np.zeros((nc, 3), dtype=np.float64)
        qw = np.zeros((nc, 3), dtype=np.float64)
        tel = np.zeros(6, dtype=np.float64)
        c_cfg = cfg.to_c()
        rep = SolverReportC()
        rc = self._dll.cfd_solver_phase5c_qmom_step(
            nc, ctypes.byref(c_cfg), m_io.ctypes.data_as(_DBL_P),
            qx.ctypes.data_as(_DBL_P), qw.ctypes.data_as(_DBL_P),
            tel.ctypes.data_as(_DBL_P), ctypes.byref(rep),
        )
        if rc != 0:
            raise RuntimeError(f"cfd_solver_phase5c_qmom_step failed with rc={rc}")
        return {
            "moments": m_io, "quad_x": qx, "quad_w": qw,
            "all_realizable": bool(tel[0] > 0.5),
            "max_m3_rel_err": float(tel[1]), "max_wheeler_rel_err": float(tel[2]),
            "min_m0": float(tel[3]), "max_m0": float(tel[4]),
            "eqmom_variance": float(tel[5]), "elapsed_ms": float(rep.elapsed_ms),
        }

    def verify_cuda_parity(self, n_items: int = 512) -> Dict[str, Any]:
        """Verifies all 4 zero-atomic Gather-Only Phase 5C kernels (CPU vs GPU)."""
        max_err = np.zeros(4, dtype=np.float64)
        cpu_ms = np.zeros(4, dtype=np.float64)
        gpu_ms = np.zeros(4, dtype=np.float64)
        gpu_used = ctypes.c_int32(0)
        rc = self._dll.cfd_solver_phase5c_verify_cuda_parity(
            int(n_items),
            max_err.ctypes.data_as(_DBL_P), cpu_ms.ctypes.data_as(_DBL_P),
            gpu_ms.ctypes.data_as(_DBL_P), ctypes.byref(gpu_used),
        )
        if rc != 0:
            raise RuntimeError(f"cfd_solver_phase5c_verify_cuda_parity failed with rc={rc}")
        names = ("lpbf_heat", "visco_logconf", "dem_contact", "qmom_pbe")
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
