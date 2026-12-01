"""Extended Sprint 2.5D Solver Python Wrapper: All-Mach EOS, 7 Turbulence + 5 Continuum Models,
Harmonic Balance, Boundary Force Integration, Plane Slicer, and Live OS-SHM Streaming."""

from __future__ import annotations

import ctypes
from dataclasses import dataclass
from enum import IntEnum
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

import numpy as np

from backend.meshing.models import UnstructuredMesh
from backend.native_rust.mesh_handle import MeshHandle
from backend.solver.insitu_postproc import compute_insitu_fields
from backend.solver.native_driver import (
    NativeSolverConfig,
    PatchBC,
    SolverConfigC,
    SolverPatchBcC,
    SolverReportC,
    SolverResult,
    _extract_mesh_arrays,
    _raise_on_status,
    get_solver_dll,
)


class SolverThermoConfigC(ctypes.Structure):
    _fields_ = [
        ("eos_mode", ctypes.c_int32),
        ("transport_mode", ctypes.c_int32),
        ("enable_viscous_heating", ctypes.c_int32),
        ("enable_pressure_work", ctypes.c_int32),
        ("p_ref", ctypes.c_double),
        ("r_specific", ctypes.c_double),
        ("gamma", ctypes.c_double),
        ("p_inf", ctypes.c_double),
        ("t_crit", ctypes.c_double),
        ("p_crit", ctypes.c_double),
        ("omega_ac", ctypes.c_double),
        ("suth_c1", ctypes.c_double),
        ("suth_s", ctypes.c_double),
        ("prandtl", ctypes.c_double),
    ]


class SolverTurbulenceModel(IntEnum):
    LAMINAR = 0
    K_OMEGA_SST = 1
    SA_NOFT2 = 2
    REALIZABLE_KE = 3
    WALE_LES = 4
    VREMAN_LES = 5
    SST_IDDES = 6
    SA_IDDES = 7
    STANDARD_KE = 8
    RNG_KE = 9
    STANDARD_K_OMEGA = 10
    BSL_K_OMEGA = 11
    GEKO = 12
    WJ_BSL_EARSM = 13
    SST_SAS = 14
    SST_SBES = 15
    SST_DDES = 16
    SMAGORINSKY_LES = 17
    DYNAMIC_SMAGORINSKY_LES = 18
    TRANSITION_KKL_OMEGA = 19
    TRANSITION_SST_4EQN = 20
    RSM_SSG = 21
    RSM_LRR = 22


class SolverTurbulenceConfigC(ctypes.Structure):
    _fields_ = [
        ("model", ctypes.c_int32),
        ("wall_law", ctypes.c_int32),
        ("enable_curvature_corr", ctypes.c_int32),
        ("enable_gamma_transition", ctypes.c_int32),
        ("enable_compressibility_corr", ctypes.c_int32),
        ("enable_low_re_corr", ctypes.c_int32),
        ("pr_t", ctypes.c_double),
        ("c_sgs", ctypes.c_double),
        ("k_inlet", ctypes.c_double),
        ("omega_inlet", ctypes.c_double),
        ("nu_t_inlet", ctypes.c_double),
        ("turb_alpha", ctypes.c_double),
        ("enable_kato_launder", ctypes.c_int32),
        ("enable_qcr_corner", ctypes.c_int32),
        ("enable_prod_limiter", ctypes.c_int32),
        ("enable_wall_dist_free", ctypes.c_int32),
        ("sbes_les_submodel", ctypes.c_int32),
        ("pad1", ctypes.c_int32),
        ("prod_clip_factor", ctypes.c_double),
        ("sc_t", ctypes.c_double),
        ("a1_sst", ctypes.c_double),
        ("beta_star", ctypes.c_double),
        ("geko_c_sep", ctypes.c_double),
        ("geko_c_nw", ctypes.c_double),
        ("geko_c_mix", ctypes.c_double),
        ("geko_c_jet", ctypes.c_double),
        ("geko_c_bf_tur", ctypes.c_double),
        ("geko_c_bf_lam", ctypes.c_double),
        ("qcr_c_cr1", ctypes.c_double),
    ]


class SolverContinuumConfigC(ctypes.Structure):
    _fields_ = [
        ("rheology_mode", ctypes.c_int32),
        ("enable_porous", ctypes.c_int32),
        ("porous_region_id", ctypes.c_int32),
        ("pad0", ctypes.c_int32),
        ("mu_0", ctypes.c_double),
        ("mu_inf", ctypes.c_double),
        ("k_cons", ctypes.c_double),
        ("n_index", ctypes.c_double),
        ("lambda_cy", ctypes.c_double),
        ("a_cy", ctypes.c_double),
        ("tau_y", ctypes.c_double),
        ("m_papanastasiou", ctypes.c_double),
        ("darcy_inv_k", ctypes.c_double * 3),
        ("forchheimer_c2", ctypes.c_double * 3),
    ]


class SolverExecConfigC(ctypes.Structure):
    _fields_ = [
        ("backend_mode", ctypes.c_int32),
        ("gpu_precond_mode", ctypes.c_int32),
        ("enable_implicit_wls", ctypes.c_int32),
        ("enable_thomas_lines", ctypes.c_int32),
        ("enable_visc_transpose", ctypes.c_int32),
        ("compress_flux_mode", ctypes.c_int32),
        ("enable_emood", ctypes.c_int32),
        ("pad0", ctypes.c_int32),
        ("emood_beta", ctypes.c_double),
    ]


class SolverHarmonicConfigC(ctypes.Structure):
    _fields_ = [
        ("n_harmonics", ctypes.c_int32),
        ("max_hb_iters", ctypes.c_int32),
        ("forcing_patch_id", ctypes.c_int32),
        ("pad0", ctypes.c_int32),
        ("omega_rad_s", ctypes.c_double),
        ("pseudo_cfl_hb", ctypes.c_double),
        ("tol_hb", ctypes.c_double),
        ("forcing_amp_u", ctypes.c_double * 3),
        ("forcing_amp_p", ctypes.c_double),
    ]


class SolverForcesReportC(ctypes.Structure):
    _fields_ = [
        ("fp", ctypes.c_double * 3),
        ("fv", ctypes.c_double * 3),
        ("ftotal", ctypes.c_double * 3),
        ("q_wall", ctypes.c_double),
        ("area_total", ctypes.c_double),
        ("p_mean", ctypes.c_double),
    ]


@dataclass
class ThermoConfig:
    eos_mode: int = 0
    transport_mode: int = 0
    enable_viscous_heating: bool = False
    enable_pressure_work: bool = False
    p_ref: float = 101325.0
    r_specific: float = 287.058
    gamma: float = 1.4
    p_inf: float = 0.0
    t_crit: float = 304.13
    p_crit: float = 7.3773e6
    omega_ac: float = 0.2239
    suth_c1: float = 1.458e-6
    suth_s: float = 110.4
    prandtl: float = 0.71

    def to_c(self) -> SolverThermoConfigC:
        return SolverThermoConfigC(
            eos_mode=int(self.eos_mode),
            transport_mode=int(self.transport_mode),
            enable_viscous_heating=1 if self.enable_viscous_heating else 0,
            enable_pressure_work=1 if self.enable_pressure_work else 0,
            p_ref=float(self.p_ref),
            r_specific=float(self.r_specific),
            gamma=float(self.gamma),
            p_inf=float(self.p_inf),
            t_crit=float(self.t_crit),
            p_crit=float(self.p_crit),
            omega_ac=float(self.omega_ac),
            suth_c1=float(self.suth_c1),
            suth_s=float(self.suth_s),
            prandtl=float(self.prandtl),
        )


@dataclass
class TurbulenceConfig:
    model: int = 0
    wall_law: int = 0
    enable_curvature_corr: bool = False
    enable_gamma_transition: bool = False
    enable_compressibility_corr: bool = False
    enable_low_re_corr: bool = False
    pr_t: float = 0.85
    c_sgs: float = 0.325
    k_inlet: float = 1e-3
    omega_inlet: float = 1.0
    nu_t_inlet: float = 1e-5
    turb_alpha: float = 0.7
    enable_kato_launder: bool = False
    enable_qcr_corner: bool = False
    enable_prod_limiter: bool = True
    enable_wall_dist_free: bool = False
    sbes_les_submodel: int = 0
    prod_clip_factor: float = 10.0
    sc_t: float = 0.7
    a1_sst: float = 0.31
    beta_star: float = 0.09
    geko_c_sep: float = 1.75
    geko_c_nw: float = 0.5
    geko_c_mix: float = -999.0
    geko_c_jet: float = 0.9
    geko_c_bf_tur: float = 2.0
    geko_c_bf_lam: float = 25.0
    qcr_c_cr1: float = 0.3

    def to_c(self) -> SolverTurbulenceConfigC:
        return SolverTurbulenceConfigC(
            model=int(self.model),
            wall_law=int(self.wall_law),
            enable_curvature_corr=1 if self.enable_curvature_corr else 0,
            enable_gamma_transition=1 if self.enable_gamma_transition else 0,
            enable_compressibility_corr=1 if self.enable_compressibility_corr else 0,
            enable_low_re_corr=1 if self.enable_low_re_corr else 0,
            pr_t=float(self.pr_t),
            c_sgs=float(self.c_sgs),
            k_inlet=float(self.k_inlet),
            omega_inlet=float(self.omega_inlet),
            nu_t_inlet=float(self.nu_t_inlet),
            turb_alpha=float(self.turb_alpha),
            enable_kato_launder=1 if self.enable_kato_launder else 0,
            enable_qcr_corner=1 if self.enable_qcr_corner else 0,
            enable_prod_limiter=1 if self.enable_prod_limiter else -1,
            enable_wall_dist_free=1 if self.enable_wall_dist_free else 0,
            sbes_les_submodel=int(self.sbes_les_submodel),
            pad1=0,
            prod_clip_factor=float(self.prod_clip_factor),
            sc_t=float(self.sc_t),
            a1_sst=float(self.a1_sst),
            beta_star=float(self.beta_star),
            geko_c_sep=float(self.geko_c_sep),
            geko_c_nw=float(self.geko_c_nw),
            geko_c_mix=float(self.geko_c_mix),
            geko_c_jet=float(self.geko_c_jet),
            geko_c_bf_tur=float(self.geko_c_bf_tur),
            geko_c_bf_lam=float(self.geko_c_bf_lam),
            qcr_c_cr1=float(self.qcr_c_cr1),
        )


@dataclass
class ContinuumConfig:
    rheology_mode: int = 0
    enable_porous: bool = False
    porous_region_id: int = 0
    mu_0: float = 1.0
    mu_inf: float = 1e-4
    k_cons: float = 1e-3
    n_index: float = 1.0
    lambda_cy: float = 1.0
    a_cy: float = 2.0
    tau_y: float = 0.0
    m_papanastasiou: float = 100.0
    darcy_inv_k: Tuple[float, float, float] = (0.0, 0.0, 0.0)
    forchheimer_c2: Tuple[float, float, float] = (0.0, 0.0, 0.0)

    def to_c(self) -> SolverContinuumConfigC:
        return SolverContinuumConfigC(
            rheology_mode=int(self.rheology_mode),
            enable_porous=1 if self.enable_porous else 0,
            porous_region_id=int(self.porous_region_id),
            pad0=0,
            mu_0=float(self.mu_0),
            mu_inf=float(self.mu_inf),
            k_cons=float(self.k_cons),
            n_index=float(self.n_index),
            lambda_cy=float(self.lambda_cy),
            a_cy=float(self.a_cy),
            tau_y=float(self.tau_y),
            m_papanastasiou=float(self.m_papanastasiou),
            darcy_inv_k=(ctypes.c_double * 3)(*[float(v) for v in self.darcy_inv_k]),
            forchheimer_c2=(ctypes.c_double * 3)(*[float(v) for v in self.forchheimer_c2]),
        )


@dataclass
class ExecConfig:
    backend_mode: int = 0
    gpu_precond_mode: int = 1
    enable_implicit_wls: bool = False
    enable_thomas_lines: bool = False
    enable_visc_transpose: bool = True
    compress_flux_mode: int = 0
    enable_emood: bool = True
    emood_beta: float = 0.08
    shm_ring_name: Optional[str] = None

    def to_c(self) -> SolverExecConfigC:
        return SolverExecConfigC(
            backend_mode=int(self.backend_mode),
            gpu_precond_mode=int(self.gpu_precond_mode),
            enable_implicit_wls=1 if self.enable_implicit_wls else 0,
            enable_thomas_lines=1 if self.enable_thomas_lines else 0,
            enable_visc_transpose=1 if self.enable_visc_transpose else 0,
            compress_flux_mode=int(self.compress_flux_mode),
            enable_emood=1 if self.enable_emood else 0,
            pad0=0,
            emood_beta=float(self.emood_beta),
        )


@dataclass
class HarmonicConfig:
    n_harmonics: int = 1
    max_hb_iters: int = 80
    forcing_patch_id: int = 0
    omega_rad_s: float = 1.0
    pseudo_cfl_hb: float = 0.8
    tol_hb: float = 1e-6
    forcing_amp_u: Tuple[float, float, float] = (0.0, 0.0, 0.0)
    forcing_amp_p: float = 0.0

    def to_c(self) -> SolverHarmonicConfigC:
        return SolverHarmonicConfigC(
            n_harmonics=int(self.n_harmonics),
            max_hb_iters=int(self.max_hb_iters),
            forcing_patch_id=int(self.forcing_patch_id),
            pad0=0,
            omega_rad_s=float(self.omega_rad_s),
            pseudo_cfl_hb=float(self.pseudo_cfl_hb),
            tol_hb=float(self.tol_hb),
            forcing_amp_u=(ctypes.c_double * 3)(*[float(v) for v in self.forcing_amp_u]),
            forcing_amp_p=float(self.forcing_amp_p),
        )


@dataclass
class PatchForces:
    patch_name: str
    fp: np.ndarray
    fv: np.ndarray
    ftotal: np.ndarray
    q_wall: float
    area_total: float
    p_mean: float


class ExtendedFVMSolver:
    """High-level wrapper over Sprint 2.5D native C-ABI endpoints."""

    def __init__(self, strict_native: bool = True) -> None:
        self._dll = get_solver_dll(strict_native=strict_native)
        if self._dll is None:
            raise RuntimeError("cfd_solver_native shared library unavailable")
        self._bind_all()

    def _bind_all(self) -> None:
        d = self._dll
        assert d is not None
        d.cfd_solver_run_flow_ex.restype = ctypes.c_int32
        d.cfd_solver_run_flow_ex.argtypes = [
            ctypes.c_int64, ctypes.c_int64,
            ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
            ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
            ctypes.c_void_p, ctypes.c_int32, ctypes.c_void_p,
            ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
            ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
            ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
        ]
        d.cfd_solver_run_compressible.restype = ctypes.c_int32
        d.cfd_solver_run_compressible.argtypes = [
            ctypes.c_int64, ctypes.c_int64,
            ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
            ctypes.c_void_p, ctypes.c_void_p, ctypes.c_int32, ctypes.c_void_p,
            ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
            ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
        ]
        d.cfd_solver_run_harmonic_balance.restype = ctypes.c_int32
        d.cfd_solver_run_harmonic_balance.argtypes = [
            ctypes.c_int64, ctypes.c_int64,
            ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
            ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
            ctypes.c_int32, ctypes.c_void_p,
            ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
            ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
        ]
        d.cfd_solver_compute_boundary_forces.restype = ctypes.c_int32
        d.cfd_solver_compute_boundary_forces.argtypes = [
            ctypes.c_int64, ctypes.c_int64,
            ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
            ctypes.c_int32, ctypes.c_void_p,
            ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
            ctypes.c_void_p,
        ]
        d.cfd_solver_slice_plane.restype = ctypes.c_int32
        d.cfd_solver_slice_plane.argtypes = [
            ctypes.c_int64, ctypes.c_int64,
            ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
            ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
            ctypes.c_void_p, ctypes.c_void_p, ctypes.c_int32,
            ctypes.c_void_p, ctypes.c_void_p,
        ]
        d.cfd_solver_verify_gpu_precond_parity.restype = ctypes.c_int32
        d.cfd_solver_verify_gpu_precond_parity.argtypes = [
            ctypes.c_int32, ctypes.c_int32, ctypes.c_int32,
            ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
        ]

    def solve_flow_ex(
        self,
        mesh: Union[UnstructuredMesh, MeshHandle],
        patches: Sequence[PatchBC],
        cfg: NativeSolverConfig,
        exec_cfg: Optional[ExecConfig] = None,
        thermo_cfg: Optional[ThermoConfig] = None,
        turb_cfg: Optional[TurbulenceConfig] = None,
        cont_cfg: Optional[ContinuumConfig] = None,
        u_init: Optional[np.ndarray] = None,
        p_init: Optional[np.ndarray] = None,
        t_init: Optional[np.ndarray] = None,
        turb_init: Optional[np.ndarray] = None,
        wall_dist: Optional[np.ndarray] = None,
        cell_kappa: Optional[np.ndarray] = None,
        cell_region: Optional[np.ndarray] = None,
    ) -> Dict[str, Any]:
        assert self._dll is not None
        arrs = _extract_mesh_arrays(mesh)
        nc = int(len(arrs["cell_volumes"]))
        nf = int(len(arrs["owner"]))
        u = np.zeros((nc, 3), dtype=np.float64) if u_init is None else np.ascontiguousarray(u_init, dtype=np.float64).copy()
        p = np.zeros(nc, dtype=np.float64) if p_init is None else np.ascontiguousarray(p_init, dtype=np.float64).copy()
        t = np.full(nc, cfg.t_ref, dtype=np.float64) if t_init is None else np.ascontiguousarray(t_init, dtype=np.float64).copy()
        turb = np.zeros((nc, 2), dtype=np.float64) if turb_init is None else np.ascontiguousarray(turb_init, dtype=np.float64).copy()
        if turb_init is None and turb_cfg is not None:
            m_int = int(turb_cfg.model)
            turb[:, 0] = turb_cfg.nu_t_inlet if m_int in (2, 6) else turb_cfg.k_inlet
            if m_int in (3, 8, 9, 21, 22):
                turb[:, 1] = max(0.09 * turb_cfg.k_inlet * turb_cfg.omega_inlet, 1e-4)
            else:
                turb[:, 1] = turb_cfg.omega_inlet
        rho = np.full(nc, cfg.rho, dtype=np.float64)
        face_mass = np.zeros(nf, dtype=np.float64)

        bcs = list(patches)
        p_arr = (SolverPatchBcC * len(bcs))(*[b.to_c() for b in bcs]) if bcs else None
        cfg_c = cfg.to_c()
        ex_c = (exec_cfg or ExecConfig()).to_c()
        th_c = (thermo_cfg or ThermoConfig()).to_c()
        tb_c = (turb_cfg or TurbulenceConfig()).to_c()
        ct_c = (cont_cfg or ContinuumConfig()).to_c()
        rep_c = SolverReportC()

        kap_arr = np.ascontiguousarray(cell_kappa, dtype=np.float64) if cell_kappa is not None else None
        reg_arr = np.ascontiguousarray(cell_region, dtype=np.int32) if cell_region is not None else arrs["cell_regions"]
        wd_arr = np.ascontiguousarray(wall_dist, dtype=np.float64) if wall_dist is not None else None

        rc = self._dll.cfd_solver_run_flow_ex(
            ctypes.c_int64(nc), ctypes.c_int64(nf),
            arrs["owner"].ctypes.data, arrs["neighbour"].ctypes.data,
            arrs["cell_centres"].ctypes.data, arrs["cell_volumes"].ctypes.data,
            arrs["face_centres"].ctypes.data, arrs["face_areas"].ctypes.data,
            kap_arr.ctypes.data if kap_arr is not None else None,
            reg_arr.ctypes.data if reg_arr is not None else None,
            wd_arr.ctypes.data if wd_arr is not None else None,
            ctypes.c_int32(len(bcs)), ctypes.cast(p_arr, ctypes.c_void_p) if p_arr is not None else None,
            ctypes.byref(cfg_c), ctypes.byref(ex_c), ctypes.byref(th_c), ctypes.byref(tb_c), ctypes.byref(ct_c),
            u.ctypes.data, p.ctypes.data, t.ctypes.data, turb.ctypes.data, rho.ctypes.data, face_mass.ctypes.data,
            ctypes.byref(rep_c),
        )
        _raise_on_status(self._dll, int(rc))

        shm_writer = None
        if exec_cfg is not None and exec_cfg.shm_ring_name:
            from backend.native_rust.shm_field_ring import ShmFieldRingWriter

            ins = compute_insitu_fields(mesh, u, patch_bcs=bcs, rho=float(np.mean(rho)), mu=cfg.mu)
            payload_bytes = (nc * 16 + nf * 4) * 8 + 16384
            shm_writer = ShmFieldRingWriter(exec_cfg.shm_ring_name, payload_bytes)
            shm_writer.publish_fields(
                int(rep_c.iterations),
                float(cfg.dt * rep_c.iterations),
                {
                    "p": p,
                    "U": u,
                    "T": t,
                    "Q": ins.q_criterion,
                    "lambda2": ins.lambda2,
                    "wss": ins.wall_shear_stress,
                },
            )

        return {
            "u": u,
            "p": p,
            "t": t,
            "turb": turb,
            "rho": rho,
            "face_mass": face_mass,
            "shm_writer": shm_writer,
            "report": SolverResult.from_report(rep_c, u=u, p=p, t=t, face_mass=face_mass),
        }

    def solve_compressible(
        self,
        mesh: Union[UnstructuredMesh, MeshHandle],
        patches: Sequence[PatchBC],
        cfg: NativeSolverConfig,
        thermo_cfg: ThermoConfig,
        exec_cfg: Optional[ExecConfig] = None,
        rho_init: Optional[np.ndarray] = None,
        u_init: Optional[np.ndarray] = None,
        p_init: Optional[np.ndarray] = None,
        t_init: Optional[np.ndarray] = None,
    ) -> Dict[str, Any]:
        assert self._dll is not None
        arrs = _extract_mesh_arrays(mesh)
        nc = int(len(arrs["cell_volumes"]))
        nf = int(len(arrs["owner"]))
        rho = np.full(nc, cfg.rho, dtype=np.float64) if rho_init is None else np.ascontiguousarray(rho_init, dtype=np.float64).copy()
        u = np.zeros((nc, 3), dtype=np.float64) if u_init is None else np.ascontiguousarray(u_init, dtype=np.float64).copy()
        p = np.zeros(nc, dtype=np.float64) if p_init is None else np.ascontiguousarray(p_init, dtype=np.float64).copy()
        t = np.full(nc, cfg.t_ref, dtype=np.float64) if t_init is None else np.ascontiguousarray(t_init, dtype=np.float64).copy()

        bcs = list(patches)
        p_arr = (SolverPatchBcC * len(bcs))(*[b.to_c() for b in bcs]) if bcs else None
        cfg_c = cfg.to_c()
        ex_c = (exec_cfg or ExecConfig()).to_c()
        th_c = thermo_cfg.to_c()
        rep_c = SolverReportC()
        rc = self._dll.cfd_solver_run_compressible(
            ctypes.c_int64(nc), ctypes.c_int64(nf),
            arrs["owner"].ctypes.data, arrs["neighbour"].ctypes.data,
            arrs["cell_centres"].ctypes.data, arrs["cell_volumes"].ctypes.data,
            arrs["face_centres"].ctypes.data, arrs["face_areas"].ctypes.data,
            ctypes.c_int32(len(bcs)), ctypes.cast(p_arr, ctypes.c_void_p) if p_arr is not None else None,
            ctypes.byref(cfg_c), ctypes.byref(ex_c), ctypes.byref(th_c),
            rho.ctypes.data, u.ctypes.data, p.ctypes.data, t.ctypes.data, ctypes.byref(rep_c),
        )
        _raise_on_status(self._dll, int(rc))
        return {"rho": rho, "u": u, "p": p, "t": t, "report": SolverResult.from_report(rep_c, u=u, p=p, t=t)}

    def solve_harmonic_balance(
        self,
        mesh: Union[UnstructuredMesh, MeshHandle],
        patches: Sequence[PatchBC],
        cfg: NativeSolverConfig,
        hb_cfg: HarmonicConfig,
        thermo_cfg: Optional[ThermoConfig] = None,
        turb_cfg: Optional[TurbulenceConfig] = None,
        exec_cfg: Optional[ExecConfig] = None,
        u_slices_init: Optional[np.ndarray] = None,
        p_slices_init: Optional[np.ndarray] = None,
    ) -> Dict[str, Any]:
        assert self._dll is not None
        arrs = _extract_mesh_arrays(mesh)
        nc = int(len(arrs["cell_volumes"]))
        nf = int(len(arrs["owner"]))
        n_t = 2 * max(1, min(3, hb_cfg.n_harmonics)) + 1
        u_sl = np.zeros((n_t, nc, 3), dtype=np.float64) if u_slices_init is None else np.ascontiguousarray(u_slices_init, dtype=np.float64).copy()
        p_sl = np.zeros((n_t, nc), dtype=np.float64) if p_slices_init is None else np.ascontiguousarray(p_slices_init, dtype=np.float64).copy()
        t_sl = np.full((n_t, nc), cfg.t_ref, dtype=np.float64)
        turb_sl = np.zeros((n_t, nc, 2), dtype=np.float64)

        bcs = list(patches)
        p_arr = (SolverPatchBcC * len(bcs))(*[b.to_c() for b in bcs]) if bcs else None
        cfg_c = cfg.to_c()
        ex_c = (exec_cfg or ExecConfig()).to_c()
        th_c = (thermo_cfg or ThermoConfig()).to_c()
        tb_c = (turb_cfg or TurbulenceConfig()).to_c()
        hb_c = hb_cfg.to_c()
        rep_c = SolverReportC()
        reg_arr = arrs["cell_regions"]

        rc = self._dll.cfd_solver_run_harmonic_balance(
            ctypes.c_int64(nc), ctypes.c_int64(nf),
            arrs["owner"].ctypes.data, arrs["neighbour"].ctypes.data,
            arrs["cell_centres"].ctypes.data, arrs["cell_volumes"].ctypes.data,
            arrs["face_centres"].ctypes.data, arrs["face_areas"].ctypes.data,
            None, reg_arr.ctypes.data if reg_arr is not None else None,
            ctypes.c_int32(len(bcs)), ctypes.cast(p_arr, ctypes.c_void_p) if p_arr is not None else None,
            ctypes.byref(cfg_c), ctypes.byref(ex_c), ctypes.byref(th_c), ctypes.byref(tb_c), ctypes.byref(hb_c),
            u_sl.ctypes.data, p_sl.ctypes.data, t_sl.ctypes.data, turb_sl.ctypes.data, ctypes.byref(rep_c),
        )
        _raise_on_status(self._dll, int(rc))
        return {"u_slices": u_sl, "p_slices": p_sl, "t_slices": t_sl, "report": SolverResult.from_report(rep_c)}

    def compute_boundary_forces(
        self,
        mesh: Union[UnstructuredMesh, MeshHandle],
        patches: Sequence[PatchBC],
        u_cell: np.ndarray,
        p_cell: np.ndarray,
        mu_eff: np.ndarray,
        t_cell: Optional[np.ndarray] = None,
        kappa_eff: Optional[np.ndarray] = None,
    ) -> List[PatchForces]:
        assert self._dll is not None
        arrs = _extract_mesh_arrays(mesh)
        nc = int(len(arrs["cell_volumes"]))
        nf = int(len(arrs["owner"]))
        bcs = list(patches)
        n_p = len(bcs)
        p_arr = (SolverPatchBcC * n_p)(*[b.to_c() for b in bcs]) if n_p > 0 else None
        out_arr = (SolverForcesReportC * max(1, n_p))()
        u_a = np.ascontiguousarray(u_cell, dtype=np.float64)
        p_a = np.ascontiguousarray(p_cell, dtype=np.float64)
        mu_a = np.ascontiguousarray(mu_eff, dtype=np.float64)
        t_a = np.ascontiguousarray(t_cell, dtype=np.float64) if t_cell is not None else None
        k_a = np.ascontiguousarray(kappa_eff, dtype=np.float64) if kappa_eff is not None else None

        rc = self._dll.cfd_solver_compute_boundary_forces(
            ctypes.c_int64(nc), ctypes.c_int64(nf),
            arrs["owner"].ctypes.data, arrs["neighbour"].ctypes.data,
            arrs["cell_centres"].ctypes.data, arrs["face_centres"].ctypes.data, arrs["face_areas"].ctypes.data,
            ctypes.c_int32(n_p), ctypes.cast(p_arr, ctypes.c_void_p) if p_arr is not None else None,
            u_a.ctypes.data, p_a.ctypes.data,
            t_a.ctypes.data if t_a is not None else None,
            mu_a.ctypes.data,
            k_a.ctypes.data if k_a is not None else None,
            ctypes.cast(out_arr, ctypes.c_void_p),
        )
        _raise_on_status(self._dll, int(rc))
        return [
            PatchForces(
                patch_name=bcs[i].name,
                fp=np.array(list(out_arr[i].fp), dtype=np.float64),
                fv=np.array(list(out_arr[i].fv), dtype=np.float64),
                ftotal=np.array(list(out_arr[i].ftotal), dtype=np.float64),
                q_wall=float(out_arr[i].q_wall),
                area_total=float(out_arr[i].area_total),
                p_mean=float(out_arr[i].p_mean),
            )
            for i in range(n_p)
        ]

    def slice_plane(
        self,
        mesh: Union[UnstructuredMesh, MeshHandle],
        u_cell: np.ndarray,
        p_cell: np.ndarray,
        plane_origin: Sequence[float],
        plane_normal: Sequence[float],
        t_cell: Optional[np.ndarray] = None,
        max_points: int = 8192,
    ) -> np.ndarray:
        assert self._dll is not None
        arrs = _extract_mesh_arrays(mesh)
        nc = int(len(arrs["cell_volumes"]))
        nf = int(len(arrs["owner"]))
        u_a = np.ascontiguousarray(u_cell, dtype=np.float64)
        p_a = np.ascontiguousarray(p_cell, dtype=np.float64)
        t_a = np.ascontiguousarray(t_cell, dtype=np.float64) if t_cell is not None else None
        orig = np.ascontiguousarray(plane_origin, dtype=np.float64)
        nrm = np.ascontiguousarray(plane_normal, dtype=np.float64)
        pts = np.zeros((max_points, 8), dtype=np.float64)
        cnt = ctypes.c_int32(0)

        rc = self._dll.cfd_solver_slice_plane(
            ctypes.c_int64(nc), ctypes.c_int64(nf),
            arrs["owner"].ctypes.data, arrs["neighbour"].ctypes.data,
            arrs["cell_centres"].ctypes.data, arrs["face_centres"].ctypes.data,
            u_a.ctypes.data, p_a.ctypes.data, t_a.ctypes.data if t_a is not None else None,
            orig.ctypes.data, nrm.ctypes.data, ctypes.c_int32(max_points),
            pts.ctypes.data, ctypes.byref(cnt),
        )
        _raise_on_status(self._dll, int(rc))
        return pts[: int(cnt.value)].copy()

    def verify_gpu_precond_parity(
        self, n_cells: int = 4096, precond_mode: int = 1, backend_mode: int = 2
    ) -> Dict[str, Any]:
        assert self._dll is not None
        err = ctypes.c_double(0.0)
        its = ctypes.c_int32(0)
        ms = ctypes.c_double(0.0)
        rc = self._dll.cfd_solver_verify_gpu_precond_parity(
            ctypes.c_int32(n_cells), ctypes.c_int32(precond_mode), ctypes.c_int32(backend_mode),
            ctypes.byref(err), ctypes.byref(its), ctypes.byref(ms),
        )
        _raise_on_status(self._dll, int(rc))
        return {"max_err": float(err.value), "iterations": int(its.value), "gpu_ms": float(ms.value)}
