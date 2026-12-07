"""Unified Multiphysics Pipeline Orchestrator (Phases 3A-3E + Live OS-SHM CFDFLD03 v3 Streaming)."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional

import numpy as np

from backend.meshing.models import UnstructuredMesh
from backend.native_rust.shm_field_ring import ShmFieldRingWriter
from backend.solver.acoustics import AcousticsConfig, AcousticsModel, AcousticsSolver
from backend.solver.chemistry import ChemistryConfig, ChemistrySolver
from backend.solver.multiphase_vof import MultiphaseVofSolver, VofConfig
from backend.solver.native_driver import NativeSolverConfig, PatchBC
from backend.solver.radiation_cht import ChtConfig, RadiationChtSolver, RadiationConfig
from backend.solver.solver_ex import (
    ContinuumConfig,
    ExecConfig,
    ExtendedFVMSolver,
    ThermoConfig,
    TurbulenceConfig,
)


@dataclass
class MultiphysicsCouplingPlan:
    """Declarative configuration for a coupled Phase 3A-3E multiphysics step."""

    flow_cfg: NativeSolverConfig
    exec_cfg: Optional[ExecConfig] = None
    thermo_cfg: Optional[ThermoConfig] = None
    turb_cfg: Optional[TurbulenceConfig] = None
    cont_cfg: Optional[ContinuumConfig] = None
    vof_cfg: Optional[VofConfig] = None
    chem_cfg: Optional[ChemistryConfig] = None
    rad_cfg: Optional[RadiationConfig] = None
    cht_cfg: Optional[ChtConfig] = None
    acoustics_cfg: Optional[AcousticsConfig] = None
    shm_ring_name: Optional[str] = None
    shm_payload_bytes: int = 262_144


@dataclass
class MultiphysicsStepReport:
    """Structured conservation & finiteness audit for a coupled multiphysics step (IPC-ready)."""

    step_id: int
    sim_time: float
    active_modules: List[str] = field(default_factory=list)
    all_finite: bool = True
    flow_converged: bool = False
    vof_min: Optional[float] = None
    vof_max: Optional[float] = None
    vof_mass_imbalance: Optional[float] = None
    species_min: Optional[float] = None
    species_max_sum_err: Optional[float] = None
    t_min_k: Optional[float] = None
    t_max_k: Optional[float] = None
    acoustics_converged: Optional[bool] = None
    shm_published_slot: Optional[int] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "step_id": self.step_id,
            "sim_time": self.sim_time,
            "active_modules": list(self.active_modules),
            "all_finite": self.all_finite,
            "flow_converged": self.flow_converged,
            "vof_min": self.vof_min,
            "vof_max": self.vof_max,
            "vof_mass_imbalance": self.vof_mass_imbalance,
            "species_min": self.species_min,
            "species_max_sum_err": self.species_max_sum_err,
            "t_min_k": self.t_min_k,
            "t_max_k": self.t_max_k,
            "acoustics_converged": self.acoustics_converged,
            "shm_published_slot": self.shm_published_slot,
        }


class MultiphysicsOrchestrator:
    """Operator-splitting orchestrator coupling Flow/Turb (3A), Radiation/CHT (3B), Acoustics (3C),
    Stiff Chemistry (3D), Multiphase VOF/CSF/Cavitation (3E), and crash-safe OS-SHM v3 streaming."""

    def __init__(self, plan: MultiphysicsCouplingPlan) -> None:
        self.plan = plan
        self._flow = ExtendedFVMSolver()
        self._vof = MultiphaseVofSolver() if plan.vof_cfg is not None else None
        self._chem = ChemistrySolver() if plan.chem_cfg is not None else None
        self._rad = RadiationChtSolver() if (plan.rad_cfg is not None or plan.cht_cfg is not None) else None
        self._ac = AcousticsSolver() if plan.acoustics_cfg is not None else None
        self._shm: Optional[ShmFieldRingWriter] = (
            ShmFieldRingWriter(plan.shm_ring_name, plan.shm_payload_bytes)
            if plan.shm_ring_name
            else None
        )

    def close(self) -> None:
        if self._shm is not None:
            self._shm.close()
            self._shm = None

    def __enter__(self) -> "MultiphysicsOrchestrator":
        return self

    def __exit__(self, *_exc: Any) -> None:
        self.close()

    def run_coupled_step(
        self,
        mesh: UnstructuredMesh,
        patch_bcs: List[PatchBC],
        *,
        step_id: int = 1,
        sim_time: float = 0.0,
        cell_region: Optional[np.ndarray] = None,
        cell_kappa: Optional[np.ndarray] = None,
        alpha_init: Optional[np.ndarray] = None,
        y_init: Optional[np.ndarray] = None,
        t_init: Optional[np.ndarray] = None,
        acoustics_bc_type: Optional[np.ndarray] = None,
        acoustics_bc_val: Optional[np.ndarray] = None,
    ) -> Dict[str, Any]:
        nc = int(mesh.num_cells)
        report = MultiphysicsStepReport(step_id=step_id, sim_time=sim_time)
        fields_out: Dict[str, Any] = {}
        shm_payload: Dict[str, np.ndarray] = {}

        # 1. Flow + Turbulence + Energy (Phase 3A)
        report.active_modules.append("flow_turbulence_3a")
        flow_res = self._flow.solve_flow_ex(
            mesh,
            patch_bcs,
            self.plan.flow_cfg,
            exec_cfg=self.plan.exec_cfg,
            thermo_cfg=self.plan.thermo_cfg,
            turb_cfg=self.plan.turb_cfg,
            cont_cfg=self.plan.cont_cfg,
            cell_region=cell_region,
            cell_kappa=cell_kappa,
            t_init=t_init,
        )
        u_field = flow_res["u"]
        p_field = flow_res["p"]
        t_field = flow_res["t"]
        rho_field = flow_res["rho"]
        turb_field = flow_res["turb"]
        fm_field = flow_res["face_mass"]

        report.flow_converged = bool(flow_res["report"].converged)
        fields_out.update({"u": u_field, "p": p_field, "t": t_field, "rho": rho_field, "turb": turb_field})
        shm_payload["U"] = np.ascontiguousarray(u_field, dtype=np.float64)
        shm_payload["p"] = np.ascontiguousarray(p_field, dtype=np.float64)
        shm_payload["T"] = np.ascontiguousarray(t_field, dtype=np.float64)

        # 2. Optional Multiphase VOF + Balanced-Force CSF + Patankar Cavitation (Phase 3E)
        if self._vof is not None and self.plan.vof_cfg is not None and alpha_init is not None:
            report.active_modules.append("multiphase_vof_3e")
            rho_mean = float(np.mean(rho_field)) if len(rho_field) > 0 else self.plan.flow_cfg.rho
            vol_flux = fm_field / max(rho_mean, 1e-12)
            vof_res = self._vof.step_vof(
                mesh,
                alpha_init,
                self.plan.vof_cfg,
                face_vol_flux=vol_flux,
                p_cell=p_field,
                p_rgh_init=np.zeros(nc, dtype=np.float64),
            )
            alpha_out = vof_res["alpha"]
            fields_out["alpha"] = alpha_out
            fields_out["kappa"] = vof_res["kappa"]
            shm_payload["alpha"] = np.ascontiguousarray(alpha_out, dtype=np.float64)
            report.vof_min = float(np.min(alpha_out))
            report.vof_max = float(np.max(alpha_out))
            report.vof_mass_imbalance = float(vof_res["report"].mass_imbalance)

        # 3. Optional Stiff Chemistry Strang-Split with Flow k/eps TCI (Phase 3D)
        if self._chem is not None and self.plan.chem_cfg is not None and y_init is not None:
            report.active_modules.append("stiff_chemistry_3d")
            k_t = np.maximum(turb_field[:, 0], 1e-12) if turb_field is not None else None
            eps_t = np.maximum(0.09 * turb_field[:, 0] * turb_field[:, 1], 1e-12) if turb_field is not None else None
            nu_l = np.full(nc, self.plan.flow_cfg.mu / max(self.plan.flow_cfg.rho, 1e-12), dtype=np.float64)
            chem_res = self._chem.step_chemistry(
                y_init, t_field, rho_field, self.plan.chem_cfg,
                k_turb=k_t, eps_turb=eps_t, nu_lam=nu_l,
            )
            y_out = chem_res["y"]
            t_field = chem_res["t"]
            rho_field = chem_res["rho"]
            fields_out["y"] = y_out
            fields_out["t"] = t_field
            fields_out["rho"] = rho_field
            shm_payload["Y0"] = np.ascontiguousarray(y_out[:, 0], dtype=np.float64)
            shm_payload["T"] = np.ascontiguousarray(t_field, dtype=np.float64)
            report.species_min = float(np.min(y_out))
            report.species_max_sum_err = float(np.max(np.abs(np.sum(y_out, axis=1) - 1.0)))

        # 4. Optional Radiation & Anisotropic CHT (Phase 3B)
        if self._rad is not None and (self.plan.rad_cfg is not None or self.plan.cht_cfg is not None):
            report.active_modules.append("radiation_cht_3b")
            rad_res = self._rad.solve_radiation_cht(
                mesh,
                patch_bcs,
                self.plan.flow_cfg,
                rad_cfg=self.plan.rad_cfg,
                cht_cfg=self.plan.cht_cfg,
                cell_region=cell_region,
                cell_kappa=cell_kappa,
                face_mass_flux=fm_field,
                t_init=t_field,
            )
            t_field = rad_res["t"]
            fields_out["t"] = t_field
            fields_out["g_rad"] = rad_res["g"]
            shm_payload["T"] = np.ascontiguousarray(t_field, dtype=np.float64)

        # 5. Optional Acoustics: Helmholtz-PML + Proudman RANS Noise (Phase 3C)
        if self._ac is not None and self.plan.acoustics_cfg is not None:
            report.active_modules.append("acoustics_3c")
            k_t = np.maximum(turb_field[:, 0], 0.0) if turb_field is not None else np.zeros(nc, dtype=np.float64)
            eps_t = np.maximum(0.09 * turb_field[:, 0] * turb_field[:, 1], 0.0) if turb_field is not None else np.zeros(nc, dtype=np.float64)
            ac_res = self._ac.solve_helmholtz(
                mesh,
                self.plan.acoustics_cfg,
                face_bc_type=acoustics_bc_type,
                face_bc_val=acoustics_bc_val,
                k_turb=k_t,
                eps_turb=eps_t,
                compute_gorkov=(self.plan.acoustics_cfg.model == AcousticsModel.HELMHOLTZ_PML),
            )
            fields_out["p_acoustic"] = ac_res["p_complex"]
            fields_out["proudman_pa"] = ac_res["proudman_pa"]
            report.acoustics_converged = bool(ac_res["report"].converged)
            if ac_res["proudman_pa"] is not None:
                shm_payload["P_ac"] = np.ascontiguousarray(ac_res["proudman_pa"], dtype=np.float64)

        # 6. Conservation & Finiteness Audit + Live OS-SHM v3 Publish
        report.t_min_k = float(np.min(t_field))
        report.t_max_k = float(np.max(t_field))
        for arr in shm_payload.values():
            if not np.all(np.isfinite(arr)):
                report.all_finite = False
                break

        if self._shm is not None:
            report.shm_published_slot = self._shm.publish_fields(step_id, sim_time, shm_payload)

        fields_out["report"] = report
        return fields_out
