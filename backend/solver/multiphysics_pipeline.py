"""Unified Multiphysics Pipeline Orchestrator (Phases 3A-3G + OS-SHM v3).

Couples Flow/Turbulence (3A), Radiation/CHT (3B), Acoustics (3C), Stiff
Chemistry (3D), Multiphase VOF/CSF/Cavitation (3E), Solid-FVM/FSI (3F), and
Cluster C Specialty Physics (3G: Battery, MHD, TPS, OPMIS) with a
Port-Hamiltonian Dirac SI/passivity auditor and live CFDFLD03 v3 OS-SHM
streaming.
"""

from __future__ import annotations

from dataclasses import dataclass, field
import logging
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np

from backend.meshing.models import UnstructuredMesh
from backend.native_rust.shm_field_ring import ShmFieldRingWriter
from backend.solver.acoustics import AcousticsConfig, AcousticsModel, AcousticsSolver
from backend.solver.chemistry import ChemistryConfig, ChemistrySolver
from backend.solver.cluster_c import ClusterCConfig, ClusterCMode, ClusterCSolver
from backend.solver.multiphase_vof import MultiphaseVofSolver, VofConfig
from backend.solver.native_driver import NativeSolverConfig, PatchBC
from backend.solver.phase5a_em_electrochem import (
    Phase5aBatteryConfig,
    Phase5aElectrolyzerConfig,
    Phase5aEmElectrochemSolver,
    Phase5aMhdConfig,
)
from backend.solver.radiation_cht import ChtConfig, RadiationChtSolver, RadiationConfig
from backend.solver.solid_fsi import FsiConfig, SolidConfig, SolidFsiSolver
from backend.solver.solver_ex import (
    ContinuumConfig,
    ExecConfig,
    ExtendedFVMSolver,
    ThermoConfig,
    TurbulenceConfig,
)

logger = logging.getLogger(__name__)

# SI base-unit exponent tuple: [kg, m, s, K, A, mol, cd].
SI_WATT_EXPONENTS: Tuple[int, int, int, int, int, int, int] = (1, 2, -3, 0, 0, 0, 0)

# Canonical Port-Hamiltonian Dirac interface power-conjugate pairs (e, f).
# Every pair MUST satisfy dim(e) + dim(f) == [1, 2, -3, 0, 0, 0, 0] ([W]).
PORT_HAMILTONIAN_INTERFACES: Dict[str, Dict[str, Any]] = {
    "cht_thermal": {
        "effort_name": "temperature_K",
        "effort_dim": (0, 0, 0, 1, 0, 0, 0),
        "flow_name": "entropy_rate_W_per_K",
        "flow_dim": (1, 2, -3, -1, 0, 0, 0),
    },
    "fsi_mechanical": {
        "effort_name": "interface_force_N",
        "effort_dim": (1, 1, -2, 0, 0, 0, 0),
        "flow_name": "interface_velocity_m_per_s",
        "flow_dim": (0, 1, -1, 0, 0, 0, 0),
    },
    "battery_electrothermal": {
        "effort_name": "terminal_voltage_V",
        "effort_dim": (1, 2, -3, 0, -1, 0, 0),
        "flow_name": "electric_current_A",
        "flow_dim": (0, 0, 0, 0, 1, 0, 0),
    },
    "mhd_electromagnetic": {
        "effort_name": "electric_potential_V",
        "effort_dim": (1, 2, -3, 0, -1, 0, 0),
        "flow_name": "face_current_A",
        "flow_dim": (0, 0, 0, 0, 1, 0, 0),
    },
    "tps_ablation": {
        "effort_name": "specific_enthalpy_J_per_kg",
        "effort_dim": (0, 2, -2, 0, 0, 0, 0),
        "flow_name": "mass_flux_kg_per_s",
        "flow_dim": (1, 0, -1, 0, 0, 0, 0),
    },
    "electrolyzer_electrochem": {
        "effort_name": "cell_voltage_V",
        "effort_dim": (1, 2, -3, 0, -1, 0, 0),
        "flow_name": "cell_current_A",
        "flow_dim": (0, 0, 0, 0, 1, 0, 0),
    },
    "electrochem_molar": {
        "effort_name": "chemical_potential_J_per_mol",
        "effort_dim": (1, 2, -2, 0, 0, -1, 0),
        "flow_name": "molar_rate_mol_per_s",
        "flow_dim": (0, 0, -1, 0, 0, 1, 0),
    },
    "viscoelastic_stress": {
        "effort_name": "viscoelastic_stress_Pa",
        "effort_dim": (1, -1, -2, 0, 0, 0, 0),
        "flow_name": "strain_rate_vol_m3_per_s",
        "flow_dim": (0, 3, -1, 0, 0, 0, 0),
    },
    "biot_poroelastic": {
        "effort_name": "pore_pressure_Pa",
        "effort_dim": (1, -1, -2, 0, 0, 0, 0),
        "flow_name": "darcy_vol_flux_m3_per_s",
        "flow_dim": (0, 3, -1, 0, 0, 0, 0),
    },
    "vibroacoustic_fsi": {
        "effort_name": "acoustic_pressure_Pa",
        "effort_dim": (1, -1, -2, 0, 0, 0, 0),
        "flow_name": "interface_vol_vel_m3_per_s",
        "flow_dim": (0, 3, -1, 0, 0, 0, 0),
    },
}


def verify_port_hamiltonian_power_pair(
    dim_effort: Sequence[int],
    dim_flow: Sequence[int],
) -> bool:
    """Verifies that effort * flow has exact SI dimension Watt [kg*m^2/s^3].

    Args:
      dim_effort: Length-7 SI base-unit exponent tuple for effort variable e.
      dim_flow: Length-7 SI base-unit exponent tuple for flow variable f.

    Returns:
      True if dim_effort + dim_flow == (1, 2, -3, 0, 0, 0, 0), else False.

    Raises:
      ValueError: If either exponent sequence does not have length 7.
    """
    if len(dim_effort) != 7 or len(dim_flow) != 7:
        raise ValueError("SI exponent tuples must have length 7: [kg, m, s, K, A, mol, cd].")
    return tuple(int(e) + int(f) for e, f in zip(dim_effort, dim_flow)) == SI_WATT_EXPONENTS


def audit_dirac_power_balance(
    power_a_w: float,
    power_b_w: float,
    rel_tol: float = 1e-10,
) -> Dict[str, Any]:
    """Audits runtime Dirac interface power conservation / passivity.

    A lossless Dirac coupling satisfies power_a + power_b == 0; a dissipative
    passive coupling satisfies power_a + power_b <= rel_tol * scale.

    Args:
      power_a_w: Power leaving subsystem A [W].
      power_b_w: Power leaving subsystem B [W].
      rel_tol: Relative conservation/passivity tolerance.

    Returns:
      Dictionary containing net power imbalance [W], relative imbalance,
      and boolean lossless/passive pass flags.
    """
    scale = max(abs(float(power_a_w)), abs(float(power_b_w)), 1.0)
    net_w = float(power_a_w) + float(power_b_w)
    rel_err = abs(net_w) / scale
    return {
        "power_a_w": float(power_a_w),
        "power_b_w": float(power_b_w),
        "net_power_w": net_w,
        "rel_imbalance": rel_err,
        "lossless_ok": rel_err <= rel_tol,
        "passive_ok": net_w <= rel_tol * scale,
    }


def audit_all_port_hamiltonian_contracts() -> Dict[str, bool]:
    """Verifies all registered Port-Hamiltonian SI interface contracts.

    Returns:
      Mapping from interface name to boolean Watt-dimension compliance.
    """
    return {
        name: verify_port_hamiltonian_power_pair(spec["effort_dim"], spec["flow_dim"])
        for name, spec in PORT_HAMILTONIAN_INTERFACES.items()
    }


@dataclass
class MultiphysicsCouplingPlan:
    """Declarative configuration for a coupled Phase 3A-3G multiphysics run."""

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
    solid_cfg: Optional[SolidConfig] = None
    fsi_cfg: Optional[FsiConfig] = None
    cluster_c_cfg: Optional[ClusterCConfig] = None
    phase5a_cfg: Optional[Dict[str, Any]] = None
    phase5c_cfg: Optional[Dict[str, Any]] = None
    phase5d_cfg: Optional[Dict[str, Any]] = None
    shm_ring_name: Optional[str] = None
    shm_payload_bytes: int = 262_144


@dataclass
class MultiphysicsStepReport:
    """Structured conservation & finiteness audit for a coupled step."""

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
    solid_converged: Optional[bool] = None
    solid_max_disp_m: Optional[float] = None
    mhd_charge_residual: Optional[float] = None
    battery_t_max_k: Optional[float] = None
    port_hamiltonian_valid: bool = True
    shm_published_slot: Optional[int] = None

    def to_dict(self) -> Dict[str, Any]:
        """Serializes the step report to a JSON-compatible dictionary."""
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
            "solid_converged": self.solid_converged,
            "solid_max_disp_m": self.solid_max_disp_m,
            "mhd_charge_residual": self.mhd_charge_residual,
            "battery_t_max_k": self.battery_t_max_k,
            "port_hamiltonian_valid": self.port_hamiltonian_valid,
            "shm_published_slot": self.shm_published_slot,
        }


class MultiphysicsOrchestrator:
    """Operator-splitting orchestrator coupling Phases 3A-3G and OS-SHM v3."""

    def __init__(self, plan: MultiphysicsCouplingPlan) -> None:
        self.plan = plan
        self._flow = ExtendedFVMSolver()
        self._vof = MultiphaseVofSolver() if plan.vof_cfg is not None else None
        self._chem = ChemistrySolver() if plan.chem_cfg is not None else None
        self._rad = (
            RadiationChtSolver()
            if (plan.rad_cfg is not None or plan.cht_cfg is not None)
            else None
        )
        self._ac = AcousticsSolver() if plan.acoustics_cfg is not None else None
        self._solid_fsi = (
            SolidFsiSolver()
            if (plan.solid_cfg is not None or plan.fsi_cfg is not None)
            else None
        )
        self._cluster_c = ClusterCSolver() if plan.cluster_c_cfg is not None else None
        self._shm: Optional[ShmFieldRingWriter] = (
            ShmFieldRingWriter(plan.shm_ring_name, plan.shm_payload_bytes)
            if plan.shm_ring_name
            else None
        )

    def close(self) -> None:
        """Releases any open OS-SHM ring writer handle."""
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
        solid_bc_type: Optional[np.ndarray] = None,
        solid_bc_val: Optional[np.ndarray] = None,
        b_field: Optional[np.ndarray] = None,
    ) -> Dict[str, Any]:
        """Executes one coupled operator-splitting step across active modules.

        Args:
          mesh: Unstructured polyhedral FVM mesh.
          patch_bcs: Boundary condition specifications for the flow solver.
          step_id: Monotonic step index.
          sim_time: Physical simulation time [s].
          cell_region: Optional region IDs per cell (0=fluid, 1=solid).
          cell_kappa: Optional thermal conductivity per cell [W/(m*K)].
          alpha_init: Optional initial VOF liquid fraction in [0, 1].
          y_init: Optional initial species mass fractions [n_cells, n_species].
          t_init: Optional initial cell temperature [K].
          acoustics_bc_type: Optional boundary condition types for Helmholtz.
          acoustics_bc_val: Optional boundary values for Helmholtz.
          solid_bc_type: Optional boundary condition types for Solid-FVM.
          solid_bc_val: Optional boundary values for Solid-FVM [n_faces, 3].
          b_field: Optional magnetic flux density [n_cells, 3] [T] for MHD.

        Returns:
          Dictionary of output field arrays and the `MultiphysicsStepReport`.
        """
        nc = int(mesh.num_cells)
        report = MultiphysicsStepReport(
            step_id=step_id,
            sim_time=sim_time,
            port_hamiltonian_valid=all(audit_all_port_hamiltonian_contracts().values()),
        )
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
        fields_out.update(
            {"u": u_field, "p": p_field, "t": t_field, "rho": rho_field, "turb": turb_field}
        )
        shm_payload["U"] = np.ascontiguousarray(u_field, dtype=np.float64)
        shm_payload["p"] = np.ascontiguousarray(p_field, dtype=np.float64)
        shm_payload["T"] = np.ascontiguousarray(t_field, dtype=np.float64)

        # 2. Optional Multiphase VOF + Balanced-Force CSF + Cavitation (Phase 3E)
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
            eps_t = (
                np.maximum(0.09 * turb_field[:, 0] * turb_field[:, 1], 1e-12)
                if turb_field is not None
                else None
            )
            nu_l = np.full(
                nc, self.plan.flow_cfg.mu / max(self.plan.flow_cfg.rho, 1e-12), dtype=np.float64
            )
            chem_res = self._chem.step_chemistry(
                y_init,
                t_field,
                rho_field,
                self.plan.chem_cfg,
                k_turb=k_t,
                eps_turb=eps_t,
                nu_lam=nu_l,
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
            k_t = (
                np.maximum(turb_field[:, 0], 0.0)
                if turb_field is not None
                else np.zeros(nc, dtype=np.float64)
            )
            eps_t = (
                np.maximum(0.09 * turb_field[:, 0] * turb_field[:, 1], 0.0)
                if turb_field is not None
                else np.zeros(nc, dtype=np.float64)
            )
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

        # 6. Optional Solid-FVM Thermo-Elasticity (Phase 3F)
        if self._solid_fsi is not None and self.plan.solid_cfg is not None:
            report.active_modules.append("solid_fvm_3f")
            nf = int(mesh.num_faces)
            s_bct = (
                solid_bc_type
                if solid_bc_type is not None
                else np.zeros(nf, dtype=np.int32)
            )
            s_bcv = (
                solid_bc_val
                if solid_bc_val is not None
                else np.zeros((nf, 3), dtype=np.float64)
            )
            if solid_bc_type is None:
                # Default: clamp boundary faces on min-x face to avoid rigid-body mode.
                x_min = float(np.min(mesh.face_centres[:, 0]))
                bnd = mesh.neighbour < 0
                s_bct[bnd & (mesh.face_centres[:, 0] <= x_min + 1e-9)] = 1
            s_res = self._solid_fsi.solve_solid_fvm(
                mesh,
                self.plan.solid_cfg,
                bc_type_face=s_bct,
                bc_val_face=s_bcv,
                t_cell=t_field,
            )
            fields_out["u_solid"] = s_res["u"]
            fields_out["sigma_solid"] = s_res["sigma"]
            report.solid_converged = bool(s_res["report"].converged)
            report.solid_max_disp_m = float(np.max(np.linalg.norm(s_res["u"], axis=1)))
            shm_payload["D_s"] = np.ascontiguousarray(s_res["u"], dtype=np.float64)

        # 7. Optional Cluster C Specialty Module (Phase 3G: MHD / Battery)
        if self._cluster_c is not None and self.plan.cluster_c_cfg is not None:
            cc_cfg = self.plan.cluster_c_cfg
            if cc_cfg.module_mode == ClusterCMode.MHD_4STEP:
                report.active_modules.append("mhd_4step_3g")
                b_use = (
                    b_field
                    if b_field is not None
                    else np.tile(np.array([[0.0, 1.0, 0.0]], dtype=np.float64), (nc, 1))
                )
                mhd_res = self._cluster_c.step_mhd_electric_potential(
                    mesh.owner,
                    mesh.neighbour,
                    mesh.cell_centres,
                    mesh.cell_volumes,
                    mesh.face_centres,
                    mesh.face_areas,
                    u_field,
                    b_use,
                    cc_cfg,
                )
                fields_out["phi_elec"] = mhd_res["phi"]
                fields_out["j_elec"] = mhd_res["j_cell"]
                fields_out["lorentz"] = mhd_res["lorentz"]
                fields_out["joule_heat"] = mhd_res["joule"]
                report.mhd_charge_residual = float(mhd_res["report"].mass_imbalance)
                shm_payload["J_mhd"] = np.ascontiguousarray(mhd_res["joule"], dtype=np.float64)
            elif cc_cfg.module_mode == ClusterCMode.BATTERY_ECM_ABUSE:
                report.active_modules.append("battery_runaway_3g")
                bat_res = self._cluster_c.step_battery_thermal_runaway(
                    mesh.owner,
                    mesh.neighbour,
                    mesh.cell_centres,
                    mesh.cell_volumes,
                    mesh.face_centres,
                    mesh.face_areas,
                    t_field.copy(),
                    np.full(nc, 0.8, dtype=np.float64),
                    np.zeros(nc, dtype=np.float64),
                    np.zeros(nc, dtype=np.float64),
                    np.full(nc, 0.15, dtype=np.float64),
                    np.full(nc, 0.75, dtype=np.float64),
                    np.full(nc, 0.04, dtype=np.float64),
                    np.full(nc, 1.0, dtype=np.float64),
                    np.full(nc, 0.033, dtype=np.float64),
                    cc_cfg,
                )
                t_field = bat_res["t"]
                fields_out["t"] = t_field
                fields_out["battery_telemetry"] = bat_res["telemetry"]
                report.battery_t_max_k = float(np.max(t_field))
                shm_payload["T"] = np.ascontiguousarray(t_field, dtype=np.float64)

        # 7b. Optional Phase 5A (FreeMHD-DtN, IMEX-MHD, Koopman-TDFN, PEMWE/PEMFC)
        if self.plan.phase5a_cfg is not None:
            p5a_solver = Phase5aEmElectrochemSolver()
            p5a_cfg = self.plan.phase5a_cfg
            if isinstance(p5a_cfg.get("mhd"), Phase5aMhdConfig):
                report.active_modules.append("phase5a_mhd")
                mhd5 = p5a_solver.solve_mhd_free_dtn(
                    mesh.owner, mesh.neighbour, mesh.cell_centres, mesh.cell_volumes,
                    mesh.face_centres, mesh.face_areas, p5a_cfg["mhd"], u_cell=u_field,
                )
                fields_out["phase5a_mhd"] = mhd5
                shm_payload["J_mhd"] = np.ascontiguousarray(mhd5["q_joule"], dtype=np.float64)
            if isinstance(p5a_cfg.get("battery"), Phase5aBatteryConfig):
                report.active_modules.append("phase5a_battery_koopman")
                fields_out["phase5a_battery"] = p5a_solver.run_battery_tdfn(p5a_cfg["battery"])
            if isinstance(p5a_cfg.get("electrolyzer"), Phase5aElectrolyzerConfig):
                report.active_modules.append("phase5a_electrolyzer")
                j_pts = p5a_cfg.get("j_app", [2000.0, 10000.0])
                fields_out["phase5a_electrolyzer"] = p5a_solver.eval_electrolyzer_polarization(
                    j_pts, p5a_cfg["electrolyzer"]
                )

        # 8. Conservation & Finiteness Audit + Live OS-SHM v3 Publish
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

    def run_coupled_sequence(
        self,
        mesh: UnstructuredMesh,
        patch_bcs: List[PatchBC],
        *,
        n_steps: int = 1,
        dt: float = 1e-3,
        on_step: Optional[Callable[[int, int, Dict[str, Any], MultiphysicsStepReport], None]] = None,
        should_cancel: Optional[Callable[[], bool]] = None,
        **kwargs: Any,
    ) -> Dict[str, Any]:
        """Runs a multi-step warm-started coupled sequence with NaN circuit breaker.

        Args:
          mesh: Unstructured polyhedral FVM mesh.
          patch_bcs: Boundary condition specifications for the flow solver.
          n_steps: Number of coupled steps to execute (>= 1).
          dt: Physical time increment between steps [s].
          on_step: Optional callback invoked after each step with
            `(step, n_steps, last_out, step_report)`.
          should_cancel: Optional cancellation probe checked before each step.
          **kwargs: Initial fields forwarded to `run_coupled_step`.

        Returns:
          Dictionary with final `fields`, list of `step_reports`, and `aborted`.
        """
        if n_steps < 1:
            raise ValueError("n_steps must be >= 1.")
        step_reports: List[Dict[str, Any]] = []
        state = dict(kwargs)
        last_out: Dict[str, Any] = {}
        aborted = False

        for step in range(1, n_steps + 1):
            if should_cancel is not None and should_cancel():
                aborted = True
                break
            last_out = self.run_coupled_step(
                mesh,
                patch_bcs,
                step_id=step,
                sim_time=step * float(dt),
                **state,
            )
            rep: MultiphysicsStepReport = last_out["report"]
            step_reports.append(rep.to_dict())
            if on_step is not None:
                on_step(step, n_steps, last_out, rep)
            if not rep.all_finite:
                logger.error("Non-finite field detected at coupled step %d; aborting sequence.", step)
                aborted = True
                break
            # Chain updated fields into the next warm-started step.
            if "t" in last_out:
                state["t_init"] = last_out["t"]
            if "alpha" in last_out:
                state["alpha_init"] = last_out["alpha"]
            if "y" in last_out:
                state["y_init"] = last_out["y"]

        return {
            "fields": last_out,
            "step_reports": step_reports,
            "steps_completed": len(step_reports),
            "aborted": aborted,
        }
