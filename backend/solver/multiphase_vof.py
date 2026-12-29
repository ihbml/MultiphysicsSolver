"""Phase 3E: Native Multiphase VOF (THINC/QQ + Multi-Pass MULES, Balanced-Force CSF, Cavitation, DPM/EWF)."""

from __future__ import annotations

import ctypes
from dataclasses import dataclass
from enum import IntEnum
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

import numpy as np

from backend.meshing.models import UnstructuredMesh
from backend.solver.native_driver import (
    PatchBC,
    SolverPatchBcC,
    SolverPatchBcType,
    SolverReportC,
    get_solver_dll,
)


class VofAdvectionMode(IntEnum):
    THINC_QQ_MULES = 0
    MULES_ONLY = 1


class CavitationModel(IntEnum):
    NONE = 0
    SCHNERR_SAUER = 1
    KUNZ = 2
    ZGB = 3
    LEE = 4


class SolverVofConfigC(ctypes.Structure):
    _fields_ = [
        ("advection_mode", ctypes.c_int32),
        ("mules_iters", ctypes.c_int32),
        ("cavitation_model", ctypes.c_int32),
        ("enable_csf", ctypes.c_int32),
        ("rho_l", ctypes.c_double),
        ("rho_g", ctypes.c_double),
        ("mu_l", ctypes.c_double),
        ("mu_g", ctypes.c_double),
        ("sigma", ctypes.c_double),
        ("p_vap", ctypes.c_double),
        ("thinc_beta", ctypes.c_double),
        ("c_evap", ctypes.c_double),
        ("c_cond", ctypes.c_double),
        ("bubble_n0", ctypes.c_double),
        ("dt", ctypes.c_double),
        ("gravity", ctypes.c_double * 3),
        ("p_ref", ctypes.c_double),
        ("alpha_nuc", ctypes.c_double),
    ]


@dataclass
class VofConfig:
    advection_mode: VofAdvectionMode = VofAdvectionMode.THINC_QQ_MULES
    mules_iters: int = 3
    cavitation_model: CavitationModel = CavitationModel.NONE
    enable_csf: bool = True
    rho_l: float = 1000.0
    rho_g: float = 1.0
    mu_l: float = 1e-3
    mu_g: float = 1.8e-5
    sigma: float = 0.0728
    p_vap: float = 2340.0
    thinc_beta: float = 1.5
    c_evap: float = 1.0
    c_cond: float = 1.0
    bubble_n0: float = 1e13
    dt: float = 1e-4
    gravity: Tuple[float, float, float] = (0.0, 0.0, 0.0)
    p_ref: float = 0.0
    alpha_nuc: float = 5e-4

    def to_c(self) -> SolverVofConfigC:
        return SolverVofConfigC(
            advection_mode=int(self.advection_mode),
            mules_iters=int(self.mules_iters),
            cavitation_model=int(self.cavitation_model),
            enable_csf=1 if self.enable_csf else 0,
            rho_l=float(self.rho_l),
            rho_g=float(self.rho_g),
            mu_l=float(self.mu_l),
            mu_g=float(self.mu_g),
            sigma=float(self.sigma),
            p_vap=float(self.p_vap),
            thinc_beta=float(self.thinc_beta),
            c_evap=float(self.c_evap),
            c_cond=float(self.c_cond),
            bubble_n0=float(self.bubble_n0),
            dt=float(self.dt),
            gravity=(ctypes.c_double * 3)(*map(float, self.gravity)),
            p_ref=float(self.p_ref),
            alpha_nuc=float(self.alpha_nuc),
        )


def _bind_vof(dll: ctypes.CDLL) -> None:
    if getattr(dll, "_phase3e_bound", False):
        return
    dbl_p = ctypes.POINTER(ctypes.c_double)
    i64_p = ctypes.POINTER(ctypes.c_int64)
    i32_p = ctypes.POINTER(ctypes.c_int32)

    dll.cfd_solver_step_vof_multiphase.argtypes = [
        ctypes.c_int64, ctypes.c_int64, i64_p, i64_p,
        dbl_p, dbl_p, dbl_p, dbl_p,
        dbl_p, dbl_p, dbl_p,
        ctypes.POINTER(SolverVofConfigC),
        dbl_p, dbl_p, dbl_p, dbl_p, dbl_p, dbl_p,
        ctypes.POINTER(SolverReportC),
    ]
    dll.cfd_solver_step_vof_multiphase.restype = ctypes.c_int32

    dll.cfd_solver_step_dpm_wallfilm.argtypes = [
        ctypes.c_int64, ctypes.c_int64, i64_p, i64_p,
        dbl_p, dbl_p, dbl_p, dbl_p,
        dbl_p, dbl_p,
        ctypes.POINTER(SolverVofConfigC),
        ctypes.c_int32, dbl_p, dbl_p, dbl_p, i64_p, i32_p, i32_p, dbl_p,
    ]
    dll.cfd_solver_step_dpm_wallfilm.restype = ctypes.c_int32
    if hasattr(dll, "cfd_solver_step_dpm_wallfilm_ex"):
        dll.cfd_solver_step_dpm_wallfilm_ex.argtypes = [
            ctypes.c_int64, ctypes.c_int64, i64_p, i64_p,
            dbl_p, dbl_p, dbl_p, dbl_p,
            i32_p, ctypes.c_int32, ctypes.POINTER(SolverPatchBcC),
            dbl_p, dbl_p,
            ctypes.POINTER(SolverVofConfigC),
            ctypes.c_int32, dbl_p, dbl_p, dbl_p, i64_p, i32_p, i32_p, dbl_p, dbl_p,
        ]
        dll.cfd_solver_step_dpm_wallfilm_ex.restype = ctypes.c_int32
    if hasattr(dll, "cfd_solver_run_vof_pimple"):
        dll.cfd_solver_run_vof_pimple.argtypes = [
            ctypes.c_int64, ctypes.c_int64, i64_p, i64_p,
            dbl_p, dbl_p, dbl_p, dbl_p,
            ctypes.c_int32, ctypes.POINTER(SolverPatchBcC),
            ctypes.POINTER(SolverVofConfigC),
            dbl_p, dbl_p,
            ctypes.c_int32, ctypes.c_int32, ctypes.c_int32,
            ctypes.c_double, ctypes.c_double,
            dbl_p, dbl_p, dbl_p, dbl_p, dbl_p,
            ctypes.POINTER(SolverReportC),
        ]
        dll.cfd_solver_run_vof_pimple.restype = ctypes.c_int32
    dll._phase3e_bound = True


def _infer_dpm_bc_type(name: str, patch_type_str: str = "") -> SolverPatchBcType:
    pt = patch_type_str.strip().lower()
    nm = name.strip().lower()
    if pt == "empty" or "empty" in nm or "frontandback" in nm or "front_and_back" in nm:
        return SolverPatchBcType.EMPTY
    if pt in ("symmetry", "symmetryplane") or "symmetry" in nm or nm == "sym":
        return SolverPatchBcType.SYMMETRY
    if pt in ("wall", "mappedwall"):
        return SolverPatchBcType.WALL_NOSLIP
    if "outlet" in nm or "outflow" in nm or nm == "out" or "pressure_outlet" in nm:
        return SolverPatchBcType.OUTLET_PRESSURE
    if "inlet" in nm or "inflow" in nm or nm == "in":
        return SolverPatchBcType.INLET_VELOCITY
    return SolverPatchBcType.WALL_NOSLIP


def _build_dpm_patch_inputs(
    mesh: Any,
    nf: int,
    patches: Optional[Sequence[PatchBC]] = None,
    face_patch_ids: Optional[np.ndarray] = None,
) -> Tuple[Optional[np.ndarray], List[SolverPatchBcC]]:
    p_c_list: List[SolverPatchBcC] = []
    fpatch: Optional[np.ndarray] = (
        np.ascontiguousarray(face_patch_ids, dtype=np.int32).reshape(nf)
        if face_patch_ids is not None
        else None
    )
    if patches is not None:
        p_c_list = [p.to_c() for p in patches]
        if fpatch is None and p_c_list:
            fpatch = np.full(nf, -1, dtype=np.int32)
            for idx, p in enumerate(patches):
                s = int(p.start_face)
                k = int(p.num_faces)
                if k > 0 and 0 <= s and s + k <= nf:
                    fpatch[s : s + k] = idx
        return fpatch, p_c_list

    boundaries = getattr(mesh, "boundaries", None)
    if not boundaries:
        return fpatch, p_c_list

    meta = getattr(mesh, "metadata", None) or {}
    pt_map = meta.get("patch_types", {}) if isinstance(meta, dict) else {}
    inferred: List[PatchBC] = []
    for idx, (pname, pinfo) in enumerate(boundaries.items()):
        p_type_str = str(pt_map.get(pname, "")) if isinstance(pt_map, dict) else ""
        if isinstance(pinfo, (tuple, list)) and len(pinfo) >= 2:
            s_face, n_faces = int(pinfo[0]), int(pinfo[1])
        elif isinstance(pinfo, dict):
            s_face = int(pinfo.get("start_face", pinfo.get("startFace", 0)))
            n_faces = int(pinfo.get("num_faces", pinfo.get("nFaces", 0)))
            if not p_type_str:
                p_type_str = str(pinfo.get("type", pinfo.get("patch_type", "")))
        else:
            s_face = int(getattr(pinfo, "start_face", getattr(pinfo, "startFace", 0)))
            n_faces = int(getattr(pinfo, "num_faces", getattr(pinfo, "nFaces", 0)))
            if not p_type_str:
                p_type_str = str(getattr(pinfo, "type", getattr(pinfo, "patch_type", "")))
        if n_faces <= 0 or s_face < 0 or s_face + n_faces > nf:
            continue
        inferred.append(
            PatchBC(
                name=str(pname),
                start_face=s_face,
                num_faces=n_faces,
                bc_type=_infer_dpm_bc_type(str(pname), p_type_str),
                patch_id=idx,
            )
        )
    if inferred:
        p_c_list = [p.to_c() for p in inferred]
        if fpatch is None:
            fpatch = np.full(nf, -1, dtype=np.int32)
            for idx, p in enumerate(inferred):
                fpatch[p.start_face : p.start_face + p.num_faces] = idx
    return fpatch, p_c_list


class MultiphaseVofSolver:
    """High-level wrapper for Phase 3E VOF, Balanced-Force CSF, Patankar Cavitation, and O(1) DPM/EWF."""

    def __init__(self) -> None:
        self._dll = get_solver_dll(strict_native=True)
        _bind_vof(self._dll)

    def step_vof(
        self,
        mesh: UnstructuredMesh,
        alpha_init: np.ndarray,
        config: VofConfig,
        *,
        face_vol_flux: Optional[np.ndarray] = None,
        p_cell: Optional[np.ndarray] = None,
        exact_kappa: Optional[np.ndarray] = None,
        p_rgh_init: Optional[np.ndarray] = None,
        u_init: Optional[np.ndarray] = None,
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
        def _dp(arr: Optional[np.ndarray]) -> Any:
            return arr.ctypes.data_as(dbl_p) if arr is not None else ctypes.cast(0, dbl_p)

        flux_a = np.ascontiguousarray(face_vol_flux, dtype=np.float64) if face_vol_flux is not None else None
        p_a = np.ascontiguousarray(p_cell, dtype=np.float64) if p_cell is not None else None
        ek_a = np.ascontiguousarray(exact_kappa, dtype=np.float64) if exact_kappa is not None else None
        alpha_io = np.ascontiguousarray(alpha_init, dtype=np.float64).copy()
        prgh_io = np.ascontiguousarray(p_rgh_init, dtype=np.float64).copy() if p_rgh_init is not None else None
        u_io = np.ascontiguousarray(u_init, dtype=np.float64).copy() if u_init is not None else None
        kappa_out = np.zeros(nc, dtype=np.float64)
        mdot_out = np.zeros(nc, dtype=np.float64) if config.cavitation_model != CavitationModel.NONE else None
        dmdp_out = np.zeros(nc, dtype=np.float64) if config.cavitation_model != CavitationModel.NONE else None
        rep = SolverReportC()
        c_cfg = config.to_c()

        rc = self._dll.cfd_solver_step_vof_multiphase(
            nc, nf,
            owner.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
            neighbour.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
            _dp(cc), _dp(cv), _dp(fc), _dp(fa),
            _dp(flux_a), _dp(p_a), _dp(ek_a),
            ctypes.byref(c_cfg),
            _dp(alpha_io), _dp(prgh_io), _dp(u_io), _dp(kappa_out), _dp(mdot_out), _dp(dmdp_out),
            ctypes.byref(rep),
        )
        if rc != 0:
            raise RuntimeError(f"cfd_solver_step_vof_multiphase failed with rc={rc}")
        return {
            "alpha": alpha_io,
            "p_rgh": prgh_io,
            "u": u_io,
            "kappa": kappa_out,
            "mdot_cav": mdot_out,
            "dmdot_dp": dmdp_out,
            "report": rep,
        }

    def run_vof_pimple(
        self,
        mesh: UnstructuredMesh,
        patches: Sequence[PatchBC],
        alpha_init: np.ndarray,
        u_init: np.ndarray,
        p_rgh_init: np.ndarray,
        config: VofConfig,
        *,
        n_steps: int = 1,
        n_outer: int = 2,
        n_corr: int = 2,
        max_alpha_co: float = 0.25,
        c_alpha: float = 1.0,
        patch_alpha_inlet: Optional[Sequence[float]] = None,
        exact_kappa: Optional[np.ndarray] = None,
        face_vol_flux: Optional[np.ndarray] = None,
    ) -> Dict[str, Any]:
        """Run coupled 2-phase variable-(rho, mu) + balanced-force CSF + p_rgh PIMPLE solver."""
        if not hasattr(self._dll, "cfd_solver_run_vof_pimple"):
            raise RuntimeError("Loaded native DLL does not export cfd_solver_run_vof_pimple")
        nc = int(mesh.num_cells)
        nf = int(mesh.num_faces)
        owner = np.ascontiguousarray(mesh.owner, dtype=np.int64)
        neighbour = np.ascontiguousarray(mesh.neighbour, dtype=np.int64)
        cc = np.ascontiguousarray(mesh.cell_centres, dtype=np.float64)
        cv = np.ascontiguousarray(mesh.cell_volumes, dtype=np.float64)
        fc = np.ascontiguousarray(mesh.face_centres, dtype=np.float64)
        fa = np.ascontiguousarray(mesh.face_areas, dtype=np.float64)

        p_c_list = [p.to_c() for p in patches]
        n_patches = len(p_c_list)
        p_arr = (SolverPatchBcC * n_patches)(*p_c_list) if n_patches > 0 else None

        dbl_p = ctypes.POINTER(ctypes.c_double)
        i64_p = ctypes.POINTER(ctypes.c_int64)
        def _dp(arr: Optional[np.ndarray]) -> Any:
            return arr.ctypes.data_as(dbl_p) if arr is not None else ctypes.cast(0, dbl_p)

        pa_in = (
            np.ascontiguousarray(patch_alpha_inlet, dtype=np.float64).reshape(n_patches)
            if patch_alpha_inlet is not None
            else None
        )
        ek_a = np.ascontiguousarray(exact_kappa, dtype=np.float64).reshape(nc) if exact_kappa is not None else None
        alpha_io = np.ascontiguousarray(alpha_init, dtype=np.float64).reshape(nc).copy()
        u_io = np.ascontiguousarray(u_init, dtype=np.float64).reshape(nc, 3).copy()
        prgh_io = np.ascontiguousarray(p_rgh_init, dtype=np.float64).reshape(nc).copy()
        phi_io = (
            np.ascontiguousarray(face_vol_flux, dtype=np.float64).reshape(nf).copy()
            if face_vol_flux is not None
            else np.zeros(nf, dtype=np.float64)
        )
        kappa_out = np.zeros(nc, dtype=np.float64)
        rep = SolverReportC()
        c_cfg = config.to_c()

        rc = self._dll.cfd_solver_run_vof_pimple(
            nc, nf,
            owner.ctypes.data_as(i64_p), neighbour.ctypes.data_as(i64_p),
            _dp(cc), _dp(cv), _dp(fc), _dp(fa),
            ctypes.c_int32(n_patches),
            p_arr if p_arr is not None else ctypes.cast(0, ctypes.POINTER(SolverPatchBcC)),
            ctypes.byref(c_cfg),
            _dp(pa_in), _dp(ek_a),
            ctypes.c_int32(int(n_steps)), ctypes.c_int32(int(n_outer)), ctypes.c_int32(int(n_corr)),
            ctypes.c_double(float(max_alpha_co)), ctypes.c_double(float(c_alpha)),
            _dp(alpha_io), _dp(u_io), _dp(prgh_io), _dp(phi_io), _dp(kappa_out),
            ctypes.byref(rep),
        )
        if rc != 0:
            raise RuntimeError(f"cfd_solver_run_vof_pimple failed with rc={rc} (status={rep.status})")
        return {
            "alpha": alpha_io,
            "u": u_io,
            "p_rgh": prgh_io,
            "face_vol_flux": phi_io,
            "kappa": kappa_out,
            "report": rep,
        }

    def step_dpm_wallfilm(
        self,
        mesh: UnstructuredMesh,
        u_gas: np.ndarray,
        part_pos: np.ndarray,
        part_vel: np.ndarray,
        part_diam: np.ndarray,
        part_cell: np.ndarray,
        config: VofConfig,
        *,
        t_gas: Optional[np.ndarray] = None,
        part_state: Optional[np.ndarray] = None,
        patches: Optional[Sequence[PatchBC]] = None,
        face_patch_ids: Optional[np.ndarray] = None,
    ) -> Dict[str, Any]:
        nc = int(mesh.num_cells)
        nf = int(mesh.num_faces)
        owner = np.ascontiguousarray(mesh.owner, dtype=np.int64)
        neighbour = np.ascontiguousarray(mesh.neighbour, dtype=np.int64)
        cc = np.ascontiguousarray(mesh.cell_centres, dtype=np.float64)
        cv = np.ascontiguousarray(mesh.cell_volumes, dtype=np.float64)
        fc = np.ascontiguousarray(mesh.face_centres, dtype=np.float64)
        fa = np.ascontiguousarray(mesh.face_areas, dtype=np.float64)
        ug_a = np.ascontiguousarray(u_gas, dtype=np.float64)
        tg_a = np.ascontiguousarray(t_gas, dtype=np.float64) if t_gas is not None else None

        pos_io = np.ascontiguousarray(part_pos, dtype=np.float64).reshape(-1, 3).copy()
        vel_io = np.ascontiguousarray(part_vel, dtype=np.float64).reshape(-1, 3).copy()
        diam_io = np.ascontiguousarray(part_diam, dtype=np.float64).reshape(-1).copy()
        cell_io = np.ascontiguousarray(part_cell, dtype=np.int64).reshape(-1).copy()
        n_p = int(diam_io.shape[0])
        state_io = (
            np.ascontiguousarray(part_state, dtype=np.int32).reshape(n_p).copy()
            if part_state is not None
            else np.zeros(n_p, dtype=np.int32)
        )
        hops = ctypes.c_int32(0)
        msum = np.zeros(4, dtype=np.float64)
        mesc = ctypes.c_double(0.0)
        c_cfg = config.to_c()

        dbl_p = ctypes.POINTER(ctypes.c_double)
        i64_p = ctypes.POINTER(ctypes.c_int64)
        i32_p = ctypes.POINTER(ctypes.c_int32)
        def _dp(arr: Optional[np.ndarray]) -> Any:
            return arr.ctypes.data_as(dbl_p) if arr is not None else ctypes.cast(0, dbl_p)

        if hasattr(self._dll, "cfd_solver_step_dpm_wallfilm_ex"):
            fpatch, p_c_list = _build_dpm_patch_inputs(mesh, nf, patches=patches, face_patch_ids=face_patch_ids)
            n_patches = len(p_c_list)
            p_arr = (SolverPatchBcC * n_patches)(*p_c_list) if n_patches > 0 else None
            rc = self._dll.cfd_solver_step_dpm_wallfilm_ex(
                nc, nf,
                owner.ctypes.data_as(i64_p), neighbour.ctypes.data_as(i64_p),
                _dp(cc), _dp(cv), _dp(fc), _dp(fa),
                fpatch.ctypes.data_as(i32_p) if fpatch is not None else ctypes.cast(0, i32_p),
                ctypes.c_int32(n_patches),
                p_arr if p_arr is not None else ctypes.cast(0, ctypes.POINTER(SolverPatchBcC)),
                _dp(ug_a), _dp(tg_a), ctypes.byref(c_cfg),
                n_p, _dp(pos_io), _dp(vel_io), _dp(diam_io),
                cell_io.ctypes.data_as(i64_p), state_io.ctypes.data_as(i32_p),
                ctypes.byref(hops), _dp(msum), ctypes.byref(mesc),
            )
            if rc != 0:
                raise RuntimeError(f"cfd_solver_step_dpm_wallfilm_ex failed with rc={rc}")
        else:
            rc = self._dll.cfd_solver_step_dpm_wallfilm(
                nc, nf,
                owner.ctypes.data_as(i64_p), neighbour.ctypes.data_as(i64_p),
                _dp(cc), _dp(cv), _dp(fc), _dp(fa),
                _dp(ug_a), _dp(tg_a), ctypes.byref(c_cfg),
                n_p, _dp(pos_io), _dp(vel_io), _dp(diam_io),
                cell_io.ctypes.data_as(i64_p), state_io.ctypes.data_as(i32_p),
                ctypes.byref(hops), _dp(msum),
            )
            if rc != 0:
                raise RuntimeError(f"cfd_solver_step_dpm_wallfilm failed with rc={rc}")
        return {
            "pos": pos_io,
            "vel": vel_io,
            "diam": diam_io,
            "cell": cell_io,
            "state": state_io,
            "total_hops": int(hops.value),
            "mass_after": float(msum[0]),
            "mass_film_added": float(msum[1]),
            "mass_evap_added": float(msum[2]),
            "mass_escaped": float(mesc.value),
            "mass_balance_err": float(msum[3]),
        }
