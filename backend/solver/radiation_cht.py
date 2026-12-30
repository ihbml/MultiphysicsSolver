"""Phase 3B Radiation (P1, fvDOM S4/S8 + Overhang + Sinkhorn, WSGGM, S2S) & Anisotropic Tensor CHT."""

from __future__ import annotations

import ctypes
from dataclasses import dataclass
from enum import IntEnum
from typing import Any, Dict, Optional, Sequence, Tuple, Union

import numpy as np

from backend.meshing.models import UnstructuredMesh
from backend.native_rust.mesh_handle import MeshHandle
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
from backend.solver.solver_ex import ExecConfig, SolverExecConfigC


class RadiationModel(IntEnum):
    NONE = 0
    P1 = 1
    FVDOM = 2
    S2S = 3


class ChtCouplingMode(IntEnum):
    MONOLITHIC_TENSOR = 0
    AITKEN_ROBIN_ROBIN = 1


class SolverRadiationConfigC(ctypes.Structure):
    _fields_ = [
        ("model", ctypes.c_int32),
        ("sn_order", ctypes.c_int32),
        ("enable_wsggm", ctypes.c_int32),
        ("enable_overhang_pixelation", ctypes.c_int32),
        ("enable_specular_sinkhorn", ctypes.c_int32),
        ("max_rad_iters", ctypes.c_int32),
        ("aa_depth", ctypes.c_int32),
        ("exact_isotherm_bc", ctypes.c_int32),
        ("absorption_coeff", ctypes.c_double),
        ("scattering_coeff", ctypes.c_double),
        ("phase_anisotropy", ctypes.c_double),
        ("refractive_index", ctypes.c_double),
        ("wall_emissivity", ctypes.c_double),
        ("wall_specularity", ctypes.c_double),
        ("wsggm_x_h2o", ctypes.c_double),
        ("wsggm_x_co2", ctypes.c_double),
        ("wsggm_p_pa", ctypes.c_double),
        ("rad_tol", ctypes.c_double),
    ]


class SolverChtConfigC(ctypes.Structure):
    _fields_ = [
        ("coupling_mode", ctypes.c_int32),
        ("max_cht_iters", ctypes.c_int32),
        ("enable_radiation_coupling", ctypes.c_int32),
        ("pad0", ctypes.c_int32),
        ("r_contact", ctypes.c_double),
        ("aitken_omega_init", ctypes.c_double),
        ("cht_tol", ctypes.c_double),
        ("h_robin", ctypes.c_double),
    ]


@dataclass
class RadiationConfig:
    model: int = RadiationModel.P1
    sn_order: int = 4
    enable_wsggm: int = 0
    enable_overhang_pixelation: bool = True
    enable_specular_sinkhorn: bool = True
    max_rad_iters: int = 240
    aa_depth: int = 6
    exact_isotherm_bc: bool = True
    absorption_coeff: float = 1.0
    scattering_coeff: float = 0.0
    phase_anisotropy: float = 0.0
    refractive_index: float = 1.0
    wall_emissivity: float = 0.8
    wall_specularity: float = 0.0
    wsggm_x_h2o: float = 0.1
    wsggm_x_co2: float = 0.1
    wsggm_p_pa: float = 101325.0
    rad_tol: float = 1e-10

    def to_c(self) -> SolverRadiationConfigC:
        return SolverRadiationConfigC(
            model=int(self.model),
            sn_order=int(self.sn_order),
            enable_wsggm=int(self.enable_wsggm),
            enable_overhang_pixelation=1 if self.enable_overhang_pixelation else 0,
            enable_specular_sinkhorn=1 if self.enable_specular_sinkhorn else 0,
            max_rad_iters=int(self.max_rad_iters),
            aa_depth=int(self.aa_depth),
            exact_isotherm_bc=1 if self.exact_isotherm_bc else 0,
            absorption_coeff=float(self.absorption_coeff),
            scattering_coeff=float(self.scattering_coeff),
            phase_anisotropy=float(self.phase_anisotropy),
            refractive_index=float(self.refractive_index),
            wall_emissivity=float(self.wall_emissivity),
            wall_specularity=float(self.wall_specularity),
            wsggm_x_h2o=float(self.wsggm_x_h2o),
            wsggm_x_co2=float(self.wsggm_x_co2),
            wsggm_p_pa=float(self.wsggm_p_pa),
            rad_tol=float(self.rad_tol),
        )


@dataclass
class ChtConfig:
    coupling_mode: int = ChtCouplingMode.MONOLITHIC_TENSOR
    max_cht_iters: int = 35
    enable_radiation_coupling: bool = True
    r_contact: float = 0.0
    aitken_omega_init: float = 1.0
    cht_tol: float = 1e-10
    h_robin: float = 0.0

    def to_c(self) -> SolverChtConfigC:
        return SolverChtConfigC(
            coupling_mode=int(self.coupling_mode),
            max_cht_iters=int(self.max_cht_iters),
            enable_radiation_coupling=1 if self.enable_radiation_coupling else 0,
            pad0=0,
            r_contact=float(self.r_contact),
            aitken_omega_init=float(self.aitken_omega_init),
            cht_tol=float(self.cht_tol),
            h_robin=float(self.h_robin),
        )


_RAD_BOUND = False


def _bind_rad_cht_abi(dll: ctypes.CDLL) -> None:
    global _RAD_BOUND
    if _RAD_BOUND:
        return
    c_i64p = ctypes.c_void_p
    c_f64p = ctypes.c_void_p
    dll.cfd_solver_run_radiation_cht.argtypes = [
        ctypes.c_int64, ctypes.c_int64,
        c_i64p, c_i64p, c_f64p, c_f64p, c_f64p, c_f64p,
        c_f64p, c_f64p, ctypes.c_void_p, c_f64p, c_f64p,
        ctypes.c_int32, ctypes.c_void_p, c_f64p, c_f64p,
        ctypes.POINTER(SolverConfigC), ctypes.POINTER(SolverExecConfigC),
        ctypes.POINTER(SolverRadiationConfigC), ctypes.POINTER(SolverChtConfigC),
        c_f64p, c_f64p, c_f64p, ctypes.POINTER(SolverReportC),
    ]
    dll.cfd_solver_run_radiation_cht.restype = ctypes.c_int32

    dll.cfd_solver_compute_s2s_viewfactors.argtypes = [
        ctypes.c_int32, ctypes.c_void_p, c_f64p, c_f64p, c_f64p,
        c_f64p, c_f64p, ctypes.c_int32, c_f64p, c_f64p, c_f64p,
    ]
    dll.cfd_solver_compute_s2s_viewfactors.restype = ctypes.c_int32
    _RAD_BOUND = True


class RadiationChtSolver:
    """High-level wrapper for Phase 3B Radiation (P1, fvDOM, S2S) & Tensor CHT."""

    def __init__(self) -> None:
        self._dll = get_solver_dll(strict_native=True)
        assert self._dll is not None
        _bind_rad_cht_abi(self._dll)

    def solve_radiation_cht(
        self,
        mesh: Union[UnstructuredMesh, MeshHandle],
        patches: Sequence[PatchBC],
        cfg: Optional[NativeSolverConfig] = None,
        rad_cfg: Optional[RadiationConfig] = None,
        cht_cfg: Optional[ChtConfig] = None,
        exec_cfg: Optional[ExecConfig] = None,
        t_init: Optional[np.ndarray] = None,
        g_init: Optional[np.ndarray] = None,
        cell_kappa: Optional[np.ndarray] = None,
        cell_kappa_tensor: Optional[np.ndarray] = None,
        cell_region: Optional[np.ndarray] = None,
        cell_q_vol: Optional[np.ndarray] = None,
        face_mass_flux: Optional[np.ndarray] = None,
        patch_emissivity: Optional[Sequence[float]] = None,
        patch_specularity: Optional[Sequence[float]] = None,
    ) -> Dict[str, Any]:
        assert self._dll is not None
        arrs = _extract_mesh_arrays(mesh)
        nc = int(len(arrs["cell_volumes"]))
        nf = int(len(arrs["owner"]))
        bcs = list(patches)
        cfg_obj = cfg or NativeSolverConfig()
        t = np.full(nc, cfg_obj.t_ref, dtype=np.float64) if t_init is None else np.ascontiguousarray(t_init, dtype=np.float64).copy()
        g = np.zeros(nc, dtype=np.float64) if g_init is None else np.ascontiguousarray(g_init, dtype=np.float64).copy()
        q_rad_wall = np.zeros(max(1, len(bcs)), dtype=np.float64)

        kt_arr = np.ascontiguousarray(cell_kappa_tensor, dtype=np.float64) if cell_kappa_tensor is not None else None
        k_arr = np.ascontiguousarray(cell_kappa, dtype=np.float64) if cell_kappa is not None else None
        reg_arr = np.ascontiguousarray(cell_region, dtype=np.int32) if cell_region is not None else arrs["cell_regions"]
        qv_arr = np.ascontiguousarray(cell_q_vol, dtype=np.float64) if cell_q_vol is not None else None
        if qv_arr is not None:
            if qv_arr.ndim != 1 or qv_arr.size != nc:
                raise ValueError(f"cell_q_vol must be 1D of length {nc}, got shape {qv_arr.shape}")
            if not np.all(np.isfinite(qv_arr)):
                raise ValueError("cell_q_vol contains non-finite values")
        mf_arr = np.ascontiguousarray(face_mass_flux, dtype=np.float64) if face_mass_flux is not None else None
        eps_arr = np.ascontiguousarray(patch_emissivity, dtype=np.float64) if patch_emissivity is not None else None
        sp_arr = np.ascontiguousarray(patch_specularity, dtype=np.float64) if patch_specularity is not None else None

        p_arr = (SolverPatchBcC * len(bcs))(*[b.to_c() for b in bcs]) if bcs else None
        c_cfg = cfg_obj.to_c()
        e_cfg = (exec_cfg or ExecConfig()).to_c()
        r_cfg = (rad_cfg or RadiationConfig()).to_c()
        h_cfg = (cht_cfg or ChtConfig()).to_c()
        rep_c = SolverReportC()

        rc = self._dll.cfd_solver_run_radiation_cht(
            ctypes.c_int64(nc), ctypes.c_int64(nf),
            arrs["owner"].ctypes.data, arrs["neighbour"].ctypes.data,
            arrs["cell_centres"].ctypes.data, arrs["cell_volumes"].ctypes.data,
            arrs["face_centres"].ctypes.data, arrs["face_areas"].ctypes.data,
            kt_arr.ctypes.data if kt_arr is not None else None,
            k_arr.ctypes.data if k_arr is not None else None,
            reg_arr.ctypes.data if reg_arr is not None else None,
            qv_arr.ctypes.data if qv_arr is not None else None,
            mf_arr.ctypes.data if mf_arr is not None else None,
            ctypes.c_int32(len(bcs)), ctypes.cast(p_arr, ctypes.c_void_p) if p_arr is not None else None,
            eps_arr.ctypes.data if eps_arr is not None else None,
            sp_arr.ctypes.data if sp_arr is not None else None,
            ctypes.byref(c_cfg), ctypes.byref(e_cfg), ctypes.byref(r_cfg), ctypes.byref(h_cfg),
            t.ctypes.data, g.ctypes.data, q_rad_wall.ctypes.data, ctypes.byref(rep_c),
        )
        _raise_on_status(self._dll, int(rc))
        return {
            "t": t,
            "g": g,
            "q_rad_wall": q_rad_wall[:len(bcs)],
            "report": SolverResult.from_report(rep_c, t=t),
        }

    def compute_s2s_viewfactors(
        self,
        polygons: Sequence[np.ndarray],
        inward_normals: np.ndarray,
        areas: Optional[np.ndarray] = None,
        emissivities: Optional[np.ndarray] = None,
        temperatures: Optional[np.ndarray] = None,
        enable_sinkhorn: bool = True,
    ) -> Dict[str, np.ndarray]:
        assert self._dll is not None
        m = len(polygons)
        offsets = [0]
        verts = []
        comp_areas = []
        for poly in polygons:
            p = np.asarray(poly, dtype=np.float64)
            verts.append(p.reshape(-1, 3))
            offsets.append(offsets[-1] + len(p))
            v0 = p[0]
            a_sum = 0.0
            for k in range(1, len(p) - 1):
                a_sum += 0.5 * float(np.linalg.norm(np.cross(p[k] - v0, p[k + 1] - v0)))
            comp_areas.append(a_sum)
        off_arr = np.asarray(offsets, dtype=np.int32)
        v_arr = np.ascontiguousarray(np.vstack(verts), dtype=np.float64)
        n_arr = np.ascontiguousarray(inward_normals, dtype=np.float64)
        a_arr = np.ascontiguousarray(areas if areas is not None else comp_areas, dtype=np.float64)
        eps_arr = np.ascontiguousarray(emissivities, dtype=np.float64) if emissivities is not None else None
        t_arr = np.ascontiguousarray(temperatures, dtype=np.float64) if temperatures is not None else None

        vf = np.zeros((m, m), dtype=np.float64)
        j_rad = np.zeros(m, dtype=np.float64) if (eps_arr is not None and t_arr is not None) else None
        q_net = np.zeros(m, dtype=np.float64) if (eps_arr is not None and t_arr is not None) else None
        rc = self._dll.cfd_solver_compute_s2s_viewfactors(
            ctypes.c_int32(m), off_arr.ctypes.data, v_arr.ctypes.data, n_arr.ctypes.data, a_arr.ctypes.data,
            eps_arr.ctypes.data if eps_arr is not None else None,
            t_arr.ctypes.data if t_arr is not None else None,
            ctypes.c_int32(1 if enable_sinkhorn else 0),
            vf.ctypes.data,
            j_rad.ctypes.data if j_rad is not None else None,
            q_net.ctypes.data if q_net is not None else None,
        )
        _raise_on_status(self._dll, int(rc))
        out: Dict[str, np.ndarray] = {"vf": vf, "areas": a_arr}
        if j_rad is not None and q_net is not None:
            out["radiosity"] = j_rad
            out["q_net"] = q_net
        return out


def verify_gpu_radiation_parity(mode: int = -1) -> Tuple[float, float, float]:
    """Run CUDA vs CPU parity verification for S2S BVH (0), Wavefront-fvDOM (1), P1 (2), CHT (3), or all (-1)."""
    dll = get_solver_dll(strict_native=True)
    assert dll is not None
    dll.cfd_solver_verify_gpu_radiation_parity.restype = ctypes.c_int32
    dll.cfd_solver_verify_gpu_radiation_parity.argtypes = [
        ctypes.c_int32,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
    ]
    max_err = ctypes.c_double(0.0)
    cpu_ms = ctypes.c_double(0.0)
    gpu_ms = ctypes.c_double(0.0)
    rc = dll.cfd_solver_verify_gpu_radiation_parity(
        ctypes.c_int32(int(mode)),
        ctypes.byref(max_err),
        ctypes.byref(cpu_ms),
        ctypes.byref(gpu_ms),
    )
    _raise_on_status(dll, int(rc))
    return float(max_err.value), float(cpu_ms.value), float(gpu_ms.value)
