"""IPC Multiphysics Bridge for Phases 3A-3G, Hardware Discovery & OS-SHM v3.

Provides JSON-RPC 2.0 handlers for `physics.capabilities` and
`solver.run_multiphysics`, plus the `multiphysics_cpp20` mode of `solver.start`.
"""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Tuple
import uuid

import numpy as np

from backend.meshing.models import UnstructuredMesh
from backend.solver.acoustics import AcousticsConfig, AcousticsModel, AcousticsPrecond
from backend.solver.chemistry import (
    ChemistryConfig,
    ChemistryIntegrator,
    ChemistryMechanism,
    ChemistryTciMode,
)
from backend.solver.cluster_c import ClusterCConfig, ClusterCMode
from backend.solver.phase5a_em_electrochem import (
    Phase5aBatteryMode,
    Phase5aElectrolyzerMode,
    Phase5aEosType,
    Phase5aMhdMode,
)
from backend.solver.phase5c_mfg_visco_dem import (
    Phase5cDragModel,
    Phase5cElasticModel,
    Phase5cInterfaceScheme,
    Phase5cViscosityModel,
)
from backend.solver.phase5d_special_physics import (
    Phase5dBiotVibroMode,
    Phase5dDugksMode,
    Phase5dIcingRegime,
)
from backend.solver.hardware_autotuner import probe_hardware
from backend.solver.insitu_postproc import get_cuda_info
from backend.solver.multiphase_vof import CavitationModel, VofAdvectionMode, VofConfig
from backend.solver.multiphysics_pipeline import (
    PORT_HAMILTONIAN_INTERFACES,
    MultiphysicsCouplingPlan,
    MultiphysicsOrchestrator,
    audit_all_port_hamiltonian_contracts,
)
from backend.solver.native_driver import (
    NativeSolverConfig,
    PatchBC,
    SolverCouplingMode,
    SolverPatchBcType,
    SolverThermalBcType,
    get_solver_dll,
)
from backend.solver.radiation_cht import ChtConfig, RadiationConfig, RadiationModel
from backend.solver.solid_fsi import (
    FsiConfig,
    SolidConfig,
    SolidMaterialModel,
    SolidTransientMode,
)
from backend.solver.solver_ex import (
    ContinuumConfig,
    ExecConfig,
    SolverTurbulenceModel,
    ThermoConfig,
    TurbulenceConfig,
)

logger = logging.getLogger(__name__)

# UI-ready parameter schemas for Phase 3A-3G modules (for Rust wgpu/egui Cockpit).
PHASE3_MODULE_SCHEMAS: Dict[str, Dict[str, Any]] = {
    "phase3a_turbulence": {
        "name": "Turbulence & Wall Laws (23 Models)",
        "models": [m.name for m in SolverTurbulenceModel],
        "fields_out": ["U", "p", "T", "k", "omega", "nut"],
    },
    "phase3b_radiation_cht": {
        "name": "Radiation (P1/fvDOM/WSGGM/S2S) & Anisotropic CHT",
        "models": [m.name for m in RadiationModel],
        "fields_out": ["T", "G_rad"],
    },
    "phase3c_acoustics": {
        "name": "Acoustics (Helmholtz-PML, CSL, Gor'kov, Proudman, FWH)",
        "models": [m.name for m in AcousticsModel],
        "preconditioners": [p.name for p in AcousticsPrecond],
        "fields_out": ["p_acoustic", "proudman_pa", "gorkov_U"],
    },
    "phase3d_chemistry": {
        "name": "Species & Stiff Chemistry (ROS3P, MPRK22, EDC/PaSR, Catalysis)",
        "mechanisms": [m.name for m in ChemistryMechanism],
        "integrators": [i.name for i in ChemistryIntegrator],
        "tci_modes": [t.name for t in ChemistryTciMode],
        "fields_out": ["Y", "T", "rho"],
    },
    "phase3e_multiphase_vof": {
        "name": "Multiphase VOF (THINC/QQ, MULES, CSF, Cavitation, DPM/EWF)",
        "advection_modes": [a.name for a in VofAdvectionMode],
        "cavitation_models": [c.name for c in CavitationModel],
        "fields_out": ["alpha", "kappa", "p_rgh", "mdot_cav"],
    },
    "phase3f_solid_fsi": {
        "name": "3D Solid-FVM, Partitioned IQN-ILS/RBF-ALE/DGCL, Eulerian FSI & AMI/HB",
        "material_models": [m.name for m in SolidMaterialModel],
        "transient_modes": [t.name for t in SolidTransientMode],
        "fields_out": ["D_s", "sigma_solid", "Psi_logconf"],
    },
    "phase3g_cluster_c": {
        "name": "Cluster C (Battery Runaway, 4-Step MHD, PICA TPS, OPMIS SPH-FVM)",
        "modes": [m.name for m in ClusterCMode],
        "fields_out": ["T", "phi_elec", "J_mhd", "lorentz", "beta_char"],
    },
    "phase5a_em_electrochem": {
        "name": "Phase 5A Electromagnetics (FreeMHD-DtN, IMEX-MHD), Koopman-TDFN Battery & PEMWE/PEMFC",
        "mhd_modes": [m.name for m in Phase5aMhdMode],
        "eos_types": [e.name for e in Phase5aEosType],
        "battery_modes": [b.name for b in Phase5aBatteryMode],
        "electrolyzer_modes": [e.name for e in Phase5aElectrolyzerMode],
        "fields_out": ["A_vec", "B", "phi_e", "J", "lorentz", "q_joule", "v_term", "s_l_cl", "n_dot_h2"],
    },
    "phase5c_mfg_visco_dem": {
        "name": "Phase 5C LPBF Melting/Fresnel, High-Wi Log-Conformation, 4-Way CFD-DEM & QMOM/EQMOM",
        "interface_schemes": [s.name for s in Phase5cInterfaceScheme],
        "elastic_models": [m.name for m in Phase5cElasticModel],
        "viscosity_models": [v.name for v in Phase5cViscosityModel],
        "drag_models": [d.name for d in Phase5cDragModel],
        "fields_out": ["E", "T", "f_liq", "psi", "B", "tau", "particles", "moments"],
    },
    "phase5d_special_physics": {
        "name": "Phase 5D Icing (faMesh), All-Knudsen AP-DUGKS & Charring Ablation, LTNE/Biot & Vibroacoustics",
        "icing_regimes": [r.name for r in Phase5dIcingRegime],
        "dugks_modes": [m.name for m in Phase5dDugksMode],
        "biot_vibro_modes": [b.name for b in Phase5dBiotVibroMode],
        "fields_out": ["b_ice", "t_surf", "f_freeze", "ux", "kn_gll", "t_ablation", "rho_char", "u_z", "p_pore", "u_vibro", "p_acoustic"],
    },
}


def get_physics_capabilities() -> Dict[str, Any]:
    """Returns live native solver capabilities, hardware profile & Dirac ports.

    Returns:
      JSON-serializable capabilities payload for CLI/frontend discovery.
    """
    dll_loaded = False
    try:
        dll_loaded = get_solver_dll(strict_native=False) is not None
    except Exception as exc:  # pragma: no cover - defensive fallback
        logger.warning("Native solver DLL probe failed: %s", exc)

    cuda_info = get_cuda_info() if dll_loaded else {"cuda_compiled": False, "device_count": 0}
    hw = probe_hardware()
    ph_audit = audit_all_port_hamiltonian_contracts()

    return {
        "native_solver_available": dll_loaded,
        "cuda": cuda_info,
        "hardware": {
            "cpu_cores": hw.physical_cores,
            "logical_cpus": hw.logical_cpus,
            "ram_total_gb": round(hw.total_ram_gib, 2),
            "recommended_backend": hw.recommended_backend,
            "gpus": [
                {
                    "name": g.name,
                    "vram_gb": round(g.vram_mib / 1024.0, 2),
                    "compute_cap": g.compute_capability,
                    "policy": g.recommended_backend,
                }
                for g in hw.gpus
            ],
        },
        "modules": PHASE3_MODULE_SCHEMAS,
        "port_hamiltonian_interfaces": {
            name: {
                "effort_name": spec["effort_name"],
                "effort_dim": list(spec["effort_dim"]),
                "flow_name": spec["flow_name"],
                "flow_dim": list(spec["flow_dim"]),
                "si_watt_valid": ph_audit[name],
            }
            for name, spec in PORT_HAMILTONIAN_INTERFACES.items()
        },
        "all_port_hamiltonian_valid": all(ph_audit.values()),
    }


def _build_box_hex_mesh(
    nx: int, ny: int, nz: int, lx: float, ly: float, lz: float
) -> Tuple[UnstructuredMesh, List[PatchBC]]:
    """Constructs a structured 3D hex box mesh for quick IPC multiphysics runs."""
    from backend.meshing.difvm_topology import compute_difvm_topology

    xs = np.linspace(0.0, lx, nx + 1)
    ys = np.linspace(0.0, ly, ny + 1)
    zs = np.linspace(0.0, lz, nz + 1)
    pts = np.array(
        [[x, y, z] for z in zs for y in ys for x in xs], dtype=np.float64
    )

    def _vid(i: int, j: int, k: int) -> int:
        return k * (ny + 1) * (nx + 1) + j * (nx + 1) + i

    cells: List[np.ndarray] = []
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                cells.append(
                    np.array(
                        [
                            _vid(i, j, k),
                            _vid(i + 1, j, k),
                            _vid(i + 1, j + 1, k),
                            _vid(i, j + 1, k),
                            _vid(i, j, k + 1),
                            _vid(i + 1, j, k + 1),
                            _vid(i + 1, j + 1, k + 1),
                            _vid(i, j + 1, k + 1),
                        ],
                        dtype=np.int64,
                    )
                )

    mesh = compute_difvm_topology(pts, cells)
    n_int = int(np.sum(mesh.neighbour >= 0))
    n_bnd = int(mesh.num_faces - n_int)
    fc = mesh.face_centres[n_int:]
    eps = 1e-9
    order = np.argsort(
        np.where(
            fc[:, 0] <= eps,
            0,
            np.where(fc[:, 0] >= lx - eps, 1, 2),
        ),
        kind="stable",
    )
    perm = np.concatenate([np.arange(n_int, dtype=np.int64), n_int + order])
    mesh.owner = mesh.owner[perm]
    mesh.neighbour = mesh.neighbour[perm]
    mesh.face_areas = mesh.face_areas[perm]
    mesh.face_centres = mesh.face_centres[perm]
    mesh.delta_f = mesh.delta_f[perm]
    mesh.k_f = mesh.k_f[perm]

    fc_sorted = mesh.face_centres[n_int:]
    c_in = int(np.sum(fc_sorted[:, 0] <= eps))
    c_out = int(np.sum(fc_sorted[:, 0] >= lx - eps))
    c_wall = n_bnd - c_in - c_out
    mesh.boundaries = {
        "inlet": (n_int, c_in),
        "outlet": (n_int + c_in, c_out),
        "walls": (n_int + c_in + c_out, c_wall),
    }
    patch_bcs = [
        PatchBC(
            name="inlet",
            start_face=n_int,
            num_faces=c_in,
            bc_type=SolverPatchBcType.INLET_VELOCITY,
            u_val=(0.1, 0.0, 0.0),
            t_bc_type=SolverThermalBcType.FIXED_VALUE,
            t_val=300.0,
            patch_id=0,
        ),
        PatchBC(
            name="outlet",
            start_face=n_int + c_in,
            num_faces=c_out,
            bc_type=SolverPatchBcType.OUTLET_PRESSURE,
            p_val=0.0,
            patch_id=1,
        ),
        PatchBC(
            name="walls",
            start_face=n_int + c_in + c_out,
            num_faces=c_wall,
            bc_type=SolverPatchBcType.WALL_NOSLIP,
            t_bc_type=SolverThermalBcType.FIXED_VALUE,
            t_val=320.0,
            patch_id=2,
        ),
    ]
    return mesh, patch_bcs


def _validate_preflight_configs(plan: MultiphysicsCouplingPlan) -> List[str]:
    """Performs cross-module physics sanity validation before native execution."""
    warnings: List[str] = []
    if plan.solid_cfg is not None:
        if plan.solid_cfg.young_modulus <= 0.0:
            raise ValueError("solid_config.young_modulus must be > 0 [Pa].")
        if not (-1.0 < plan.solid_cfg.poisson_ratio < 0.5):
            raise ValueError("solid_config.poisson_ratio must lie in (-1, 0.5).")
    if plan.vof_cfg is not None and plan.vof_cfg.dt <= 0.0:
        raise ValueError("vof_config.dt must be > 0 [s].")
    if plan.chem_cfg is not None and plan.chem_cfg.dt <= 0.0:
        raise ValueError("chem_config.dt must be > 0 [s].")
    if plan.cluster_c_cfg is not None and plan.cluster_c_cfg.dt <= 0.0:
        raise ValueError("cluster_c_config.dt must be > 0 [s].")
    if plan.vof_cfg is not None and plan.thermo_cfg is not None:
        warnings.append("VOF combined with custom ThermoConfig: ensure incompressible reference rho.")
    return warnings


def _build_plan_from_params(params: Dict[str, Any]) -> MultiphysicsCouplingPlan:
    """Parses JSON-RPC dictionary parameters into a MultiphysicsCouplingPlan."""
    flow_raw = dict(params.get("flow_config") or params.get("solver_config") or {})
    if "coupling_mode" in flow_raw and isinstance(flow_raw["coupling_mode"], str):
        flow_raw["coupling_mode"] = SolverCouplingMode[flow_raw["coupling_mode"].upper()]
    flow_cfg = NativeSolverConfig(**flow_raw) if flow_raw else NativeSolverConfig(max_iters=30)

    def _opt(key: str, cls: Any) -> Any:
        raw = params.get(key)
        return cls(**raw) if isinstance(raw, dict) else None

    turb_cfg = _opt("turb_config", TurbulenceConfig)
    if turb_cfg is not None and isinstance(turb_cfg.model, str):
        turb_cfg.model = SolverTurbulenceModel[turb_cfg.model.upper()]
    rad_cfg = _opt("rad_config", RadiationConfig)
    if rad_cfg is not None and isinstance(rad_cfg.model, str):
        rad_cfg.model = RadiationModel[rad_cfg.model.upper()]
    ac_cfg = _opt("acoustics_config", AcousticsConfig)
    if ac_cfg is not None and isinstance(ac_cfg.model, str):
        ac_cfg.model = AcousticsModel[ac_cfg.model.upper()]
    cc_cfg = _opt("cluster_c_config", ClusterCConfig)
    if cc_cfg is not None and isinstance(cc_cfg.module_mode, str):
        cc_cfg.module_mode = ClusterCMode[cc_cfg.module_mode.upper()]

    return MultiphysicsCouplingPlan(
        flow_cfg=flow_cfg,
        exec_cfg=_opt("exec_config", ExecConfig),
        thermo_cfg=_opt("thermo_config", ThermoConfig),
        turb_cfg=turb_cfg,
        cont_cfg=_opt("continuum_config", ContinuumConfig),
        vof_cfg=_opt("vof_config", VofConfig),
        chem_cfg=_opt("chem_config", ChemistryConfig),
        rad_cfg=rad_cfg,
        cht_cfg=_opt("cht_config", ChtConfig),
        acoustics_cfg=ac_cfg,
        solid_cfg=_opt("solid_config", SolidConfig),
        fsi_cfg=_opt("fsi_config", FsiConfig),
        cluster_c_cfg=cc_cfg,
        shm_ring_name=params.get("shm_ring_name"),
        shm_payload_bytes=int(params.get("shm_payload_bytes", 262_144)),
    )


def run_multiphysics_job(
    params: Dict[str, Any],
    *,
    case_mesh_loader: Optional[Callable[[str], Tuple[UnstructuredMesh, List[PatchBC]]]] = None,
    keep_shm_registry: Optional[Dict[str, Any]] = None,
    on_step: Optional[Callable[[int, int, Dict[str, Any], Any], None]] = None,
    should_cancel: Optional[Callable[[], bool]] = None,
    write_results: bool = False,
    write_time_dir: str = "1",
) -> Dict[str, Any]:
    """Executes a coupled Phase 3A-3G multiphysics job for JSON-RPC IPC.

    Args:
      params: JSON-RPC parameter dictionary.
      case_mesh_loader: Optional callback loading `(UnstructuredMesh, List[PatchBC])`
        from a `case_dir`.
      keep_shm_registry: Optional registry dict keeping open OS-SHM orchestrator
        handles alive across JSON-RPC responses until `solver.stop_graceful`/`abort`.

    Returns:
      JSON-serializable run report with conservation audit & SHM slot metadata.
    """
    plan = _build_plan_from_params(params)
    preflight_warnings = _validate_preflight_configs(plan)

    box_spec = params.get("box_mesh")
    case_dir = params.get("case_dir")
    if isinstance(box_spec, dict):
        mesh, patch_bcs = _build_box_hex_mesh(
            int(box_spec.get("nx", 4)),
            int(box_spec.get("ny", 4)),
            int(box_spec.get("nz", 2)),
            float(box_spec.get("lx", 0.04)),
            float(box_spec.get("ly", 0.04)),
            float(box_spec.get("lz", 0.02)),
        )
    elif case_dir and case_mesh_loader is not None and (Path(case_dir) / "constant" / "polyMesh").exists():
        mesh, patch_bcs = case_mesh_loader(str(case_dir))
    else:
        mesh, patch_bcs = _build_box_hex_mesh(4, 4, 2, 0.04, 0.04, 0.02)

    nc = int(mesh.num_cells)
    if plan.shm_ring_name:
        plan.shm_payload_bytes = max(int(plan.shm_payload_bytes), nc * 48 + 8192)
    step_kwargs: Dict[str, Any] = {}
    if plan.vof_cfg is not None:
        xc = mesh.cell_centres[:, 0]
        x_mid = 0.5 * (float(np.min(xc)) + float(np.max(xc)))
        step_kwargs["alpha_init"] = np.where(xc < x_mid, 1.0, 0.0).astype(np.float64)
    if plan.chem_cfg is not None:
        n_sp = 9 if plan.chem_cfg.mechanism_id == ChemistryMechanism.H2_O2_AR_9S else 5
        y0 = np.zeros((nc, n_sp), dtype=np.float64)
        if n_sp == 9:
            y0[:, 0], y0[:, 1], y0[:, 8] = 0.02, 0.18, 0.80
        else:
            y0[:, 0], y0[:, 1], y0[:, 4] = 0.05, 0.20, 0.75
        step_kwargs["y_init"] = y0
        step_kwargs["t_init"] = np.full(nc, float(params.get("t_init_k", 310.0)), dtype=np.float64)

    n_steps = int(params.get("n_steps", 1))
    dt_seq = float(params.get("dt", plan.flow_cfg.dt if plan.flow_cfg.dt > 0.0 else 1e-3))
    run_id = f"mp_{uuid.uuid4().hex[:8]}"

    if plan.shm_ring_name and keep_shm_registry is not None:
        orch = MultiphysicsOrchestrator(plan)
        try:
            seq = orch.run_coupled_sequence(
                mesh,
                patch_bcs,
                n_steps=n_steps,
                dt=dt_seq,
                on_step=on_step,
                should_cancel=should_cancel,
                **step_kwargs,
            )
            keep_shm_registry[run_id] = orch
        except Exception:
            orch.close()
            raise
    else:
        with MultiphysicsOrchestrator(plan) as orch:
            seq = orch.run_coupled_sequence(
                mesh,
                patch_bcs,
                n_steps=n_steps,
                dt=dt_seq,
                on_step=on_step,
                should_cancel=should_cancel,
                **step_kwargs,
            )

    written_fields: List[str] = []
    final_fields = seq.get("fields") or {}
    if write_results and case_dir and final_fields:
        from backend.core._case_ext import write_native_results_to_openfoam

        p_names = [pb.name for pb in patch_bcs] or ["wall"]
        solver_name = str(params.get("solver_name", ""))
        written_fields = write_native_results_to_openfoam(
            Path(case_dir),
            str(write_time_dir),
            final_fields.get("u"),
            final_fields.get("p"),
            final_fields.get("t"),
            p_names,
            is_compressible=any(
                k in solver_name.lower() for k in ("cht", "rho", "reacting", "buoyant")
            ),
        )

    last_report = seq["step_reports"][-1] if seq["step_reports"] else {"active_modules": []}
    return {
        "run_id": run_id,
        "status": "aborted" if seq["aborted"] else "completed",
        "solver_mode": "multiphysics_cpp20",
        "n_cells": nc,
        "steps_completed": seq["steps_completed"],
        "active_modules": last_report["active_modules"],
        "report": last_report,
        "step_reports": seq["step_reports"],
        "written_fields": written_fields,
        "port_hamiltonian_audit": audit_all_port_hamiltonian_contracts(),
        "preflight_warnings": preflight_warnings,
    }
